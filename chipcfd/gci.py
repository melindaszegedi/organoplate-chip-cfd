"""Richardson extrapolation and the grid convergence index (Celik et al. 2008, J. Fluids Eng. 130, 078001)."""
import math


def gci(f1, f2, f3, h1, h2, h3, Fs=1.25):
    """f1 on the finest grid (spacing h1), f3 on the coarsest. Returns observed order p, extrapolated value,
    relative error between the two finest grids and the fine-grid GCI (as fractions)."""
    r21, r32 = h2 / h1, h3 / h2
    e21, e32 = f2 - f1, f3 - f2
    osc = e21 * e32 < 0
    if abs(e21) < 1e-300:
        return dict(p=float("nan"), ext=f1, ea=0.0, gci=0.0, osc=False)
    s = math.copysign(1.0, e32 / e21) if e21 != 0 and e32 != 0 else 1.0
    p = abs(math.log(abs(e32 / e21))) / math.log(r21) if e32 != 0 else 2.0
    for _ in range(100):                          # fixed point for unequal ratios
        q = math.log((r21 ** p - s) / (r32 ** p - s)) if (r21 ** p - s) > 0 and (r32 ** p - s) > 0 else 0.0
        p_new = abs(math.log(abs(e32 / e21)) + q) / math.log(r21)
        if abs(p_new - p) < 1e-10:
            break
        p = p_new
    p = max(min(p, 6.0), 0.5)
    ext = (r21 ** p * f1 - f2) / (r21 ** p - 1)
    ea = abs((f1 - f2) / f1) if f1 else float("nan")
    return dict(p=p, ext=ext, ea=ea, gci=Fs * ea / (r21 ** p - 1), osc=bool(osc))
