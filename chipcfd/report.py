"""Builds the self-contained interactive report (one HTML file, works offline) from the study results."""
import base64
import gzip
import json
import math
import os

import numpy as np

from . import geometry as G

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def _clean(o):
    """numpy -> plain Python, so json can write it."""
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


def to_json(o, **kw):
    return json.dumps(_clean(o), allow_nan=True, **kw)


def _pack(arrays):
    """Concatenate typed arrays into one gzip+base64 blob with a manifest (offsets 4-byte aligned)."""
    buf, man = bytearray(), {}
    for name, (arr, t) in arrays.items():
        while len(buf) % 4:
            buf.append(0)
        a = np.ascontiguousarray(arr, dtype={"f32": np.float32, "u8": np.uint8}[t]).ravel()
        man[name] = dict(o=len(buf), n=int(a.size), t=t)
        buf += a.tobytes()
    return man, base64.b64encode(gzip.compress(bytes(buf), 6)).decode()


def _view(field, box):
    x, y = field["x"], field["y"]
    h = float(x[1] - x[0])
    ix = np.where((x > box[0] - h) & (x < box[1] + h))[0]
    iy = np.where((y > box[2] - h) & (y < box[3] + h))[0]
    sl = np.ix_(iy, ix)
    frac = field["frac"]
    mat = np.zeros(field["p"].shape, np.uint8)
    for code in (G.LANE_TOP, G.LANE_BOT, G.GEL, G.PG):
        mat[frac[code] >= 0.5] = code
    meta = dict(nx=int(ix.size), ny=int(iy.size), h=h, x0=float(x[ix[0]] - h / 2), y0=float(y[iy[0]] - h / 2),
                vx0=box[0], vy0=box[2], vw=box[1] - box[0], vh=box[3] - box[2])
    return meta, dict(p=(field["p"][sl], "f32"), ux=(field["ux"][sl], "f32"), uy=(field["uy"][sl], "f32"), mat=(mat[sl], "u8"),
                      out=(field["outlet"][sl].astype(np.uint8), "u8"))


def plan_payload(fields):
    hs = sorted(fields)
    whole = fields[25] if 25 in fields else fields[hs[len(hs) // 2]]
    win = fields[hs[0]] if hs[0] <= 12.5 else fields[12.5]
    views, arrays = {}, {}
    for name, f, box in (("whole", whole, (-5.1, 5.1, -5.1, 5.1)), ("window", win, (-2.0, 2.0, -1.0, 1.0))):
        meta, arr = _view(f, box)
        views[name] = meta
        arrays.update({f"{name}_{k}": v for k, v in arr.items()})
    man, payload = _pack(arrays)
    return dict(views=views, man=man, payload=payload)


def build(res, fields, fig_dir, fig_names, out_path, log=print):
    tpl = open(os.path.join(ROOT, "web", "report_template.html"), encoding="utf-8").read()
    three = open(os.path.join(ROOT, "web", "vendor", "three.min.js"), encoding="utf-8").read()
    orbit = open(os.path.join(ROOT, "web", "vendor", "OrbitControls.js"), encoding="utf-8").read()
    ff_path = os.path.join(ROOT, "reference", "openfoam_3d_flowfield.json")
    flow3d = open(ff_path, encoding="utf-8").read() if os.path.exists(ff_path) else "null"
    figs = {}
    for n in fig_names:
        with open(os.path.join(fig_dir, n), "rb") as fh:
            figs[n] = "data:image/png;base64," + base64.b64encode(fh.read()).decode()
    plan = plan_payload(fields)
    parts = {
        "__RESULTS__": to_json(res),
        "__PLAN__": json.dumps(plan),
        "__FLOW3D__": flow3d,
        "__FIGS__": json.dumps(figs),
        "__THREE__": three,
        "__ORBIT__": orbit,
    }
    for k, v in parts.items():
        if "</script" in v.lower():
            raise ValueError(f"{k} contains a closing script tag")
    # substitute the data placeholders first, libraries last, so nothing inside them is touched
    html = tpl
    for k in ("__RESULTS__", "__PLAN__", "__FLOW3D__", "__FIGS__", "__THREE__", "__ORBIT__"):
        i = html.index(k)
        html = html[:i] + parts[k] + html[i + len(k):]
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(html)
    log(f"   {os.path.basename(out_path)}  ({len(html) / 1e6:.1f} MB, self-contained)")
    return out_path


def summary_text(res):
    PG, XG, EX, L, REF = res["planform_gci"], res["xs_gci"], res["exact"], res["lid"], res["reference"]["of_flat"]["gci"]
    pc = lambda a, b: 100 * (a / b - 1)
    same = res.get("at_reference_point", True)
    fr = lambda v, fmt: format(v, fmt) if v == v else "     n/a"
    if not same:                                  # the 3D reference belongs to the default operating point
        nan = dict(ext=float("nan"))
        REF = {k: nan for k in REF}
    lines = [
        "OrganoPlate 3-lane 40 - flow simulation summary",
        f"run {res['meta']['date_time']}, {res['runtime_s']:.1f} s",
        "",
        f"Operating point: top lane {res['params']['op']['q_top_uL_min']} uL/min, bottom lane {res['params']['op']['q_bot_uL_min']} uL/min, "
        f"gel k = {res['params']['gel']['k']:.1e} m2",
        "",
        "Grid-extrapolated results (+- fine-grid GCI)            Python      OpenFOAM 3D   exact",
        f"  floor shear, window patch (dyn/cm2)          {XG['tau_floor_patch_dyn']['ext']:9.4f} +-{100 * XG['tau_floor_patch_dyn']['gci']:.2f}%   {fr(REF['tau_floor']['ext'], '8.4f')}   {EX['tau_patch_avg_dyn']:8.4f}",
        f"  gel cross-flow, top -> bottom (uL/min)       {PG['cross_uL_min']['ext']:9.4f} +-{100 * PG['cross_uL_min']['gci']:.2f}%   {fr(REF['cross_uLmin']['ext'], '8.4f')}",
        f"  transmural pressure, window centre (Pa)      {PG['transmural_Pa']['ext']:9.3f} +-{100 * PG['transmural_Pa']['gci']:.2f}%   {fr(REF['transmural_Pa']['ext'], '8.3f')}",
        f"  top inlet pressure (Pa)                      {PG['p_in_top_Pa']['ext']:9.3f} +-{100 * PG['p_in_top_Pa']['gci']:.2f}%   {fr(REF['p_inTop_Pa']['ext'], '8.3f')}",
        f"  bottom inlet pressure (Pa)                   {PG['p_in_bot_Pa']['ext']:9.4f} +-{100 * PG['p_in_bot_Pa']['gci']:.2f}%   {fr(REF['p_inBot_Pa']['ext'], '8.4f')}",
        "",
        f"  shear vs exact theory: {pc(XG['tau_floor_patch_dyn']['ext'], EX['tau_patch_avg_dyn']):+.3f} %   "
        f"(parallel-plate formula would give {EX['tau_parallel_plate_dyn']:.3f} dyn/cm2)",
        (f"  cross-flow vs 3D: {pc(PG['cross_uL_min']['ext'], REF['cross_uLmin']['ext']):+.1f} %,  transmural vs 3D: "
         f"{pc(PG['transmural_Pa']['ext'], REF['transmural_Pa']['ext']):+.1f} %") if same else
        "  (parameters differ from the defaults, so the 3D reference does not apply and is not compared)",
        "",
        "Pressure lid",
        f"  supply pressure: top {L['lanes']['top']['supply_gauge_mbar']:.2f} mbar, bottom {L['lanes']['bot']['supply_gauge_mbar']:.2f} mbar (gauge)",
        f"  outlet-pin bias {L['outlet_pin_bias_Pa']:.1f} Pa -> uncompensated cross-flow {L['cross_without_compensation_uL_min']:.3f} uL/min; "
        f"set top outlet {-L['compensation_top_minus_bottom_outlet_Pa']:.1f} Pa below bottom to cancel",
        f"  zero net gel flow with top outlet {-L['zero_cross_offset_Pa']:.1f} Pa below bottom",
    ]
    return "\n".join(lines) + "\n"
