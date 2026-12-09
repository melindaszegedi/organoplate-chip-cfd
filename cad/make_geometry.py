"""OrganoPlate 3-lane 40 chip, geometry v2 (MIMETAS spec sheet + MIMETAS layout drawing).
  perfusion lanes 300 x 220 um, gel lane 350 x 220 um, phaseguide strips 100 um wide with a 55 um floor ridge
  between the lanes over a 2.2 mm contact window (total window width 300+100+350+100+300 = 1150 um),
  gel meniscus pinned on the phaseguide edge with a semicircular profile (165 um chord -> 0.570 mm2 per side, spec 0.57),
  6 round lane ends (D_END) on the 3x3 well grid (pitch 4.5 mm), each with a D_END x H_HOLE hole up to its well.
Bodies:  TOP_LANE (+ its 2 holes), GEL (gel lane + PG strips + menisci + its 2 holes), BOTTOM_LANE.
v3 adds the 4 medium wells (liquid column) with the inlet capillary pin (65 um bore) and outlet pin (250 um bore).
Units mm. Run make_cad.py to write all STEP files into cad/step/."""
import json, math, os, sys
import cadquery as cq
from OCP.BOPAlgo import BOPAlgo_Builder
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS

FLAT = False                  # set True (or call export_chip(flat=True)) for the flat-meniscus variant
WP, WG, WPG, H, PGH = 0.30, 0.35, 0.10, 0.22, 0.055
LW = 2.2                      # contact window
P = 4.5                       # well pitch
D_END, H_HOLE = 0.8, 0.6      # round lane ends / holes to the wells
YW = WG / 2 + WPG             # 0.275: perfusion lane wall at the window
YC = YW + WP / 2              # 0.425: perfusion lane centreline in the window
RM = (H - PGH) / 2            # meniscus radius 0.0825
# wells and pins (v3)
WELL, LIQ = 3.6, 8.5          # well side, liquid column above the well floor
PIN_R, PIN_OFF, TIP_UP, LB = 0.397, 0.5, 3.5, 1.0
BORE_IN, BORE_OUT = 0.0325, 0.125

def sub(a, b): return (a[0] - b[0], a[1] - b[1])
def add(a, b): return (a[0] + b[0], a[1] + b[1])
def mul(a, s): return (a[0] * s, a[1] * s)
def unit(a): l = math.hypot(*a); return (a[0] / l, a[1] / l)
def rnorm(d): return (d[1], -d[0])
def dot(a, b): return a[0] * b[0] + a[1] * b[1]

def lane_outline(A, B, C, D):
    d1, d2, d3 = unit(sub(B, A)), unit(sub(C, B)), unit(sub(D, C))
    r1, r2, r3 = rnorm(d1), rnorm(d2), rnorm(d3)
    def mitre(c, ra, rb, o):
        m = unit(add(ra, rb)); return add(c, mul(m, o / dot(m, ra)))
    lo = [add(A, mul(r1, WP / 2)), mitre(B, r1, r2, WP / 2), mitre(C, r2, r3, WP / 2), add(D, mul(r3, WP / 2))]
    hi = [add(A, mul(r1, -WP / 2)), mitre(B, r1, r2, -WP / 2), mitre(C, r2, r3, -WP / 2), add(D, mul(r3, -WP / 2))]
    return lo, hi

# top lane centreline: choose the bend points so the gel-side wall is straight exactly over the 2.2 mm window
A, D = (-P, P), (P, P)
bx = -LW / 2
for _ in range(50):
    lo, hi = lane_outline(A, (bx, YC), (-bx, YC), D)
    bx += -LW / 2 - lo[1][0]
B, C = (bx, YC), (-bx, YC)
lo, hi = lane_outline(A, B, C, D)
assert abs(lo[1][0] + LW / 2) < 1e-9 and abs(lo[1][1] - YW) < 1e-9
L_lane = math.dist(A, B) + math.dist(B, C) + math.dist(C, D)

def prism(pts, z0, z1):
    return cq.Workplane("XY").workplane(offset=z0).polyline(pts).close().extrude(z1 - z0).val()
def box(x0, x1, y0, y1, z0, z1):
    return cq.Solid.makeBox(x1 - x0, y1 - y0, z1 - z0, cq.Vector(x0, y0, z0))
def cyl(x, y, z0, z1, r):
    return cq.Solid.makeCylinder(r, z1 - z0, cq.Vector(x, y, z0), cq.Vector(0, 0, 1))
def fuse(*s):
    out = s[0]
    for t in s[1:]: out = out.fuse(t)
    return out.clean()

def meniscus(sign):
    """gel meniscus pinned on the phaseguide edge y = sign*YW, from the ridge top to the ceiling"""
    if FLAT: return None
    c = cq.Solid.makeCylinder(RM, LW, cq.Vector(-LW / 2, sign * YW, PGH + RM), cq.Vector(1, 0, 0))
    half = box(-LW / 2 - 0.01, LW / 2 + 0.01, *(sorted((sign * YW, sign * (YW + RM + 0.01)))), 0, H)
    return c.intersect(half)

def lane(sign):
    pts = [(p[0], sign * p[1]) for p in lo + hi[::-1]]
    body = prism(pts, 0, H)
    for x in (-P, P):
        body = body.fuse(cyl(x, sign * P, 0, H, D_END / 2), cyl(x, sign * P, H, H + H_HOLE, D_END / 2))
    body = body.clean()
    m = meniscus(sign)
    return body.cut(m) if m is not None else body

def gel():
    parts = [box(-P, P, -WG / 2, WG / 2, 0, H)]
    for x in (-P, P):
        parts += [cyl(x, 0, 0, H, D_END / 2), cyl(x, 0, H, H + H_HOLE, D_END / 2)]
    for s in (1, -1):
        parts.append(box(-LW / 2, LW / 2, *sorted((s * WG / 2, s * YW)), PGH, H))      # gel over the phaseguide ridge
        m = meniscus(s)
        if m is not None: parts.append(m)
    return fuse(*parts)

def wells_and_pins(sign, top_lane):
    """liquid in the inlet (x<0) and outlet (x>0) wells of one perfusion lane, pins as voids, bores as fluid"""
    z0 = H + H_HOLE; body = top_lane
    for x in (-P, P):
        body = body.fuse(box(x - WELL / 2, x + WELL / 2, sign * P - WELL / 2, sign * P + WELL / 2, z0, z0 + LIQ))
    body = body.clean()
    for x in (-P, P):
        px, py = x + math.copysign(PIN_OFF, x), sign * P + sign * PIN_OFF
        tip = z0 + TIP_UP
        body = body.cut(cyl(px, py, tip, z0 + LIQ + 1.0, PIN_R))
        rb = BORE_IN if x < 0 else BORE_OUT
        body = body.fuse(cyl(px, py, tip, tip + LB, rb)).clean()
    return body

def rect_face(x0, x1, y0, y1, z):
    return cq.Face.makeFromWires(cq.Wire.makePolygon([cq.Vector(x0, y0, z), cq.Vector(x1, y0, z), cq.Vector(x1, y1, z), cq.Vector(x0, y1, z)], close=True))

def general_fuse(solids, faces):
    b = BOPAlgo_Builder()
    for s in solids: b.AddArgument(s.wrapped)
    for f in faces: b.AddArgument(f.wrapped)
    b.SetRunParallel(True); b.Perform()
    assert not b.HasErrors(), "general fuse failed"
    out = []; ex = TopExp_Explorer(b.Shape(), TopAbs_SOLID)
    while ex.More(): out.append(cq.Solid(TopoDS.Solid_s(ex.Current()))); ex.Next()
    return sorted(out, key=lambda s: -s.Center().y)



def export_chip(out_dir, flat=False):
    """v2 chip (three bodies) and, for the semicircular meniscus, v3 with wells and pins. Returns geometry info."""
    global FLAT
    FLAT = flat
    cwd = os.getcwd(); os.makedirs(out_dir, exist_ok=True); os.chdir(out_dir)
    try:
        tools = [rect_face(-0.1, 0.1, YC - 0.05, YC + 0.05, 0.0),        # top-lane floor patch at the window centre
                 rect_face(-0.1, 0.1, YC - 0.05, YC + 0.05, H)]          # top-lane ceiling patch
        top_s, gel_s, bot_s = lane(1), gel(), lane(-1)
        tag = "_flat" if FLAT else ""
        names = ["TOP_LANE", "GEL", "BOTTOM_LANE"]
        cols = [cq.Color(0.93, 0.55, 0.35), cq.Color(0.45, 0.62, 0.85), cq.Color(0.45, 0.72, 0.42)]   # MIMETAS drawing colours
        info = dict(B=B, C=C, L_lane_centreline=L_lane, window=LW, D_end=D_END, H_hole=H_HOLE, meniscus="flat" if FLAT else "semicircular")

        v2 = general_fuse([top_s, gel_s, bot_s], tools)
        asm = cq.Assembly(name="OrganoPlate3L40_chip_v2")
        for n_, s, c in zip(names, v2, cols): asm.add(s, name=n_, color=c)
        asm.export(f"chip_v2{tag}.step")
        info["v2_volumes_uL"] = {n_: s.Volume() for n_, s in zip(names, v2)}

        if not FLAT:
            top3, bot3 = wells_and_pins(1, top_s), wells_and_pins(-1, bot_s)
            v3 = general_fuse([top3, gel_s, bot3], tools)
            asm = cq.Assembly(name="OrganoPlate3L40_chip_v3_wells_pins")
            n3 = ["TOP_LANE_AND_WELLS", "GEL", "BOTTOM_LANE_AND_WELLS"]
            for n_, s, c in zip(n3, v3, cols): asm.add(s, name=n_, color=c)
            asm.export("chip_v3_wells_pins.step")
            info["v3_volumes_uL"] = {n_: s.Volume() for n_, s in zip(n3, v3)}
            # pin / bore positions for boundary selection
            info["pins"] = {f"{'IN' if x < 0 else 'OUT'}_{'TOP' if s > 0 else 'BOT'}": dict(x=x + math.copysign(PIN_OFF, x), y=s * P + s * PIN_OFF,
                            bore_top_z=H + H_HOLE + TIP_UP + LB, bore_r=BORE_IN if x < 0 else BORE_OUT) for x in (-P, P) for s in (1, -1)}
            info["liquid_surface_z"] = H + H_HOLE + LIQ

        # interface area per side (meniscus) and spec checks
        ia = 0.0
        for f in v2[0].Faces():
            sh = [g for g in v2[1].Faces() if abs(g.Area() - f.Area()) < 1e-9 and (g.Center() - f.Center()).Length < 1e-6]
            if sh: ia += f.Area()
        info["gel_top_lane_interface_mm2"] = ia
        info["spec"] = dict(perfusion_lane_uL=1.7, gel_lane_uL=1.4, interface_mm2=0.57)
        json.dump(info, open(f"geometry_v2{tag}_info.json", "w"), indent=1)
    finally:
        os.chdir(cwd)
    return info
