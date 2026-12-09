"""Minimal reader for ASCII OpenFOAM cases: mesh, U, p and phi, plus the geometry and wall shear computed here.

Only the solver output is needed (no post-processing utilities): face centres and area vectors, cell centres and volumes
are computed from the mesh exactly as OpenFOAM does (triangle / pyramid decomposition), and wall shear is
mu * (tangential velocity of the wall cell) / (normal distance), the same first-order gradient OpenFOAM's
wallShearStress uses for laminar flow. Pressure in incompressible OpenFOAM is kinematic; methods return Pa.
"""
import os
import re

import numpy as np

_NUM = re.compile(r"^\s*-?\d+(\.\d+)?([eE][-+]?\d+)?\s*$")


def _read(path):
    with open(path) as fh:
        txt = fh.read()
    cls = re.search(r"class\s+(\w+)\s*;", txt)
    i = txt.find("FoamFile")
    if i >= 0:
        depth, j = 0, txt.index("{", i)
        for k in range(j, len(txt)):
            if txt[k] == "{":
                depth += 1
            elif txt[k] == "}":
                depth -= 1
                if depth == 0:
                    txt = txt[k + 1:]
                    break
    return re.sub(r"//[^\n]*", "", txt), (cls.group(1) if cls else "")


def _list_after(txt, pos):
    """Parse 'N ( ... )' or 'N{value}' starting at pos; returns (body_text, end_pos, n)."""
    m = re.compile(r"\s*(\d+)\s*([({])").match(txt, pos)
    n = int(m.group(1))
    if m.group(2) == "{":
        end = txt.index("}", m.end())
        return "{" + txt[m.end():end] + "}", end + 1, n
    depth, k = 1, m.end()
    while depth:
        c = txt[k]
        if c == "(":
            depth += 1
        elif c == ")":
            depth -= 1
        k += 1
    return txt[m.end():k - 1], k, n


def _numbers(body, dtype=float):
    return np.array(body.replace("(", " ").replace(")", " ").split(), dtype)


def _mesh_list(path, dtype=float):
    txt, _ = _read(path)
    m = re.search(r"\d+\s*\(", txt)
    body, _, n = _list_after(txt, m.start())
    return _numbers(body, dtype), n


def _boundary(path):
    txt, _ = _read(path)
    out = {}
    for name, block in re.findall(r"(\w+)\s*\{([^}]*)\}", txt):
        nf = re.search(r"nFaces\s+(\d+)", block); sf = re.search(r"startFace\s+(\d+)", block)
        if nf and sf:
            out[name] = (int(nf.group(1)), int(sf.group(1)), re.search(r"\btype\s+(\w+)", block).group(1))
    return out


def _parse_value(txt, nc):
    txt = txt.strip().rstrip(";").strip()
    if txt.startswith("uniform"):
        v = _numbers(txt[len("uniform"):])
        return v if nc == 3 else float(v[0])
    m = re.match(r"nonuniform\s+List<\w+>", txt)
    body, _, n = _list_after(txt, m.end())
    if body.startswith("{"):
        v = _numbers(body[1:-1])
        return np.tile(v, (n, 1)) if nc == 3 else np.full(n, v[0])
    a = _numbers(body)
    return a.reshape(-1, 3) if nc == 3 else a


class Case:
    def __init__(self, path, time=None, rho=1007.0, mu=0.75e-3):
        self.path, self.rho, self.mu = path, rho, mu
        times = [d for d in os.listdir(path) if _NUM.match(d) and os.path.isdir(os.path.join(path, d))]
        self.time = str(time) if time is not None else max(times, key=float)
        pm = os.path.join(path, "constant", "polyMesh")
        self.boundary = _boundary(os.path.join(pm, "boundary"))
        pts, _ = _mesh_list(os.path.join(pm, "points"))
        self.points = pts.reshape(-1, 3)
        self.owner, _ = _mesh_list(os.path.join(pm, "owner"), np.int64)
        self.neighbour, _ = _mesh_list(os.path.join(pm, "neighbour"), np.int64)
        self.ncell = int(max(self.owner.max(), self.neighbour.max()) + 1)
        self._geometry(os.path.join(pm, "faces"))
        self._cache = {}

    # ------------------------------------------------------------------ geometry
    def _geometry(self, faces_path):
        tok, nf = _mesh_list(faces_path, np.int64)
        tl = tok.tolist()
        start, size = np.empty(nf, np.int64), np.empty(nf, np.int64)
        k = 0
        for i in range(nf):
            size[i] = tl[k]; start[i] = k + 1; k += 1 + tl[k]
        P = self.points
        fc, sf = np.zeros((nf, 3)), np.zeros((nf, 3))
        for n in np.unique(size):                                     # vectorised per polygon size
            f = np.where(size == n)[0]
            lab = tok[start[f][:, None] + np.arange(n)[None, :]]
            pts = P[lab]                                               # (m, n, 3)
            c = pts.mean(1, keepdims=True); q = np.roll(pts, -1, axis=1)
            tri = 0.5 * np.cross(pts - c, q - c)                       # (m, n, 3)
            ta = np.linalg.norm(tri, axis=2)
            sf[f] = tri.sum(1)
            fc[f] = ((c + pts + q) / 3 * ta[..., None]).sum(1) / np.maximum(ta.sum(1), 1e-300)[:, None]
        self.fc, self.sf = fc, sf
        own, nei, ni = self.owner, self.neighbour, len(self.neighbour)
        nc = self.ncell
        cnt = np.bincount(own, minlength=nc) + np.bincount(nei, minlength=nc)
        cest = np.zeros((nc, 3))
        for d in range(3):
            cest[:, d] = (np.bincount(own, fc[:, d], nc) + np.bincount(nei, fc[:ni, d], nc)) / cnt
        # pyramid decomposition (OpenFOAM primitiveMeshCellCentresAndVols)
        pv_o = np.einsum("ij,ij->i", sf, fc - cest[own]) / 3.0
        pv_n = np.einsum("ij,ij->i", sf[:ni], cest[nei] - fc[:ni]) / 3.0
        pc_o = 0.75 * fc + 0.25 * cest[own]
        pc_n = 0.75 * fc[:ni] + 0.25 * cest[nei]
        vol = np.bincount(own, pv_o, nc) + np.bincount(nei, pv_n, nc)
        cc = np.zeros((nc, 3))
        for d in range(3):
            cc[:, d] = (np.bincount(own, pv_o * pc_o[:, d], nc) + np.bincount(nei, pv_n * pc_n[:, d], nc)) / vol
        self.vol, self.cc = vol, cc

    # ------------------------------------------------------------------ fields
    def field(self, name):
        if name in self._cache:
            return self._cache[name]
        txt, cls = _read(os.path.join(self.path, self.time, name))
        nc = 3 if "Vector" in cls else 1
        i = txt.index("internalField") + len("internalField")
        j = txt.index("boundaryField")
        internal = _parse_value(txt[i:j], nc)
        if np.isscalar(internal) or np.ndim(internal) == 1 and nc == 3:
            n = len(self.neighbour) if cls.startswith("surface") else self.ncell
            internal = np.tile(internal, (n, 1)) if nc == 3 else np.full(n, internal)
        patches, bf = {}, txt[j:]
        for pname in self.boundary:
            m = re.search(r"\b" + re.escape(pname) + r"\s*\{", bf)
            if not m:
                continue
            depth, k = 1, m.end()
            while depth:
                depth += {"{": 1, "}": -1}.get(bf[k], 0); k += 1
            v = re.search(r"\bvalue\s+(.*)", bf[m.end():k - 1], re.S)
            patches[pname] = _parse_value(v.group(1), nc) if v else None
        out = dict(internal=internal, patches=patches)
        self._cache[name] = out
        return out

    @property
    def U(self):
        return self.field("U")["internal"]

    @property
    def p(self):
        return self.field("p")["internal"]

    # ------------------------------------------------------------------ patches
    def patch_range(self, patch):
        n, s, _ = self.boundary[patch]
        return s, s + n

    def patch_geometry(self, patch):
        a, b = self.patch_range(patch)
        return self.fc[a:b], self.sf[a:b]

    def flux(self, patch):
        """Net volume flow out through a patch, m3/s (negative = inflow)."""
        v = self.field("phi")["patches"].get(patch)
        return float(np.sum(v)) if v is not None else 0.0

    def patch_avg_p(self, patch):
        """Area-averaged pressure on a patch, Pa (wall-cell values where the patch is zero-gradient)."""
        a, b = self.patch_range(patch)
        v = self.field("p")["patches"].get(patch)
        if v is None:
            v = self.p[self.owner[a:b]]
        elif np.isscalar(v):
            v = np.full(b - a, v)
        w = np.linalg.norm(self.sf[a:b], axis=1)
        return float((v * w).sum() / w.sum() * self.rho)

    def wall_shear(self, patch):
        """(face centres, area vectors, wall shear stress vectors in Pa) on a no-slip wall patch."""
        a, b = self.patch_range(patch)
        fc, sf = self.fc[a:b], self.sf[a:b]
        n = sf / np.linalg.norm(sf, axis=1)[:, None]
        cell = self.owner[a:b]
        u = self.U[cell]
        d = np.abs(np.einsum("ij,ij->i", self.cc[cell] - fc, n))
        ut = u - np.einsum("ij,ij->i", u, n)[:, None] * n
        return fc, sf, self.mu * ut / d[:, None]

    def probe(self, points, values, k=4):
        """Inverse-distance interpolation of a cell field from the k nearest cell centres."""
        from scipy.spatial import cKDTree
        if "tree" not in self._cache:
            self._cache["tree"] = cKDTree(self.cc)
        d, i = self._cache["tree"].query(np.asarray(points), k=k)
        w = 1 / np.maximum(d, 1e-12)
        return (values[i] * w).sum(1) / w.sum(1)
