"""Writes every STEP file of the chip into cad/step/ (needs CadQuery: conda install -c conda-forge cadquery).

    chip_v2_flat.step                     lanes + gel as three bodies, flat gel meniscus (OpenFOAM reference geometry)
    chip_v2.step                          same with a semicircular (bulged) meniscus
    chip_v3_wells_pins.step               v2 plus the four medium wells, inlet capillary and outlet pin bores
    OrganoPlate3L40_chip_v2b_flat_cellzone.step   SimScale form: one FLOW body + an overlapping GEL_ZONE body
    OrganoPlate3L40_chip_v3b_flat_cellzone.step   same with wells and pins

The SimScale form exists because SimScale's incompressible solver wants a single fluid region; the gel becomes a porous
cell zone defined by the second body (Mesh > Cell zones). The zone is extended 25-50 um into the solid around the gel so
that the only zone surface inside the fluid is the gel/medium interface.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OUT = os.path.join(HERE, "step")

import cadquery as cq                                   # noqa: E402
import make_geometry as mg                              # noqa: E402
from OCP.BOPAlgo import BOPAlgo_Builder                 # noqa: E402
from OCP.TopAbs import TopAbs_SOLID                     # noqa: E402
from OCP.TopExp import TopExp_Explorer                  # noqa: E402
from OCP.TopoDS import TopoDS                           # noqa: E402


def imprint(solid, faces):
    b = BOPAlgo_Builder(); b.AddArgument(solid.wrapped)
    for f in faces:
        b.AddArgument(f.wrapped)
    b.Perform(); assert not b.HasErrors()
    ex = TopExp_Explorer(b.Shape(), TopAbs_SOLID); out = []
    while ex.More():
        out.append(cq.Solid(TopoDS.Solid_s(ex.Current()))); ex.Next()
    assert len(out) == 1, len(out)
    return out[0]


def gel_zone_ext(E=0.025):
    H, P, WG, LW, PGH, YW, D_END, H_HOLE = mg.H, mg.P, mg.WG, mg.LW, mg.PGH, mg.YW, mg.D_END, mg.H_HOLE
    parts = [mg.box(-P, P, -WG / 2 - E, WG / 2 + E, -2 * E, H + 2 * E)]
    for x in (-P, P):
        parts.append(mg.cyl(x, 0, -2 * E, H + H_HOLE + 2 * E, D_END / 2 + E))
    for s in (1, -1):
        parts.append(mg.box(-LW / 2 - E, LW / 2 + E, *sorted((s * WG / 2, s * YW)), PGH - E, H + 2 * E))
    return mg.fuse(*parts)


def simscale_cellzone():
    mg.FLAT = True
    tools = [mg.rect_face(-0.1, 0.1, mg.YC - 0.05, mg.YC + 0.05, 0.0), mg.rect_face(-0.1, 0.1, mg.YC - 0.05, mg.YC + 0.05, mg.H)]
    top_s, gel_s, bot_s = mg.lane(1), mg.gel(), mg.lane(-1)
    gz = gel_zone_ext()
    out = {}
    for tag, (a, c) in {"v2": (top_s, bot_s), "v3": (mg.wells_and_pins(1, top_s), mg.wells_and_pins(-1, bot_s))}.items():
        flow = imprint(a.fuse(gel_s).fuse(c).clean(), tools)
        asm = cq.Assembly(name=f"OrganoPlate3L40_{tag}_SimScale")
        asm.add(flow, name="FLOW", color=cq.Color(0.93, 0.55, 0.35))
        asm.add(gz, name="GEL_ZONE", color=cq.Color(0.45, 0.62, 0.85))
        fn = f"OrganoPlate3L40_chip_{tag}b_flat_cellzone.step"
        asm.export(os.path.join(OUT, fn))
        out[tag] = dict(file=fn, flow_volume_uL=flow.Volume(), gel_volume_uL=gel_s.Volume(), flow_faces=len(flow.Faces()))
        print("   " + fn)
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    info = {}
    print("Flat meniscus (v2)")
    info["flat"] = mg.export_chip(OUT, flat=True)
    print("   chip_v2_flat.step")
    print("Semicircular meniscus (v2, v3 with wells and pins)")
    info["semicircular"] = mg.export_chip(OUT, flat=False)
    print("   chip_v2.step, chip_v3_wells_pins.step")
    print("SimScale cell-zone form")
    info["simscale"] = simscale_cellzone()
    for fn in ("geometry_v2_info.json", "geometry_v2_flat_info.json"):
        if os.path.exists(os.path.join(OUT, fn)):
            os.remove(os.path.join(OUT, fn))
    with open(os.path.join(OUT, "geometry_info.json"), "w") as fh:
        json.dump(info, fh, indent=1, default=float)
    print("Done:", OUT)


if __name__ == "__main__":
    main()
