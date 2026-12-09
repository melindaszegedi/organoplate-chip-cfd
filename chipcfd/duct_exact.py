"""Exact fully developed laminar flow in a rectangular duct (Fourier series; White, Viscous Fluid Flow, eq. 3-48).

Width w (y direction), height h (z direction), pressure gradient G = -dp/dx > 0.
"""
import numpy as np

_trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")


def _coshratio(num, den):
    """cosh(num) / cosh(den) without overflow (num, den >= 0 arrays or scalars)."""
    num = np.abs(num); den = np.abs(den)
    return np.exp(num - den) * (1 + np.exp(-2 * num)) / (1 + np.exp(-2 * den))


def _ab(w, h):
    a, b = w / 2, h / 2          # series written for b <= a (height <= width)
    if b > a:
        raise ValueError("duct_exact expects height <= width")
    return a, b


def shape_factor(w, h, nterm=401):
    """phi in Q = w h^3 G phi / (12 mu); phi -> 1 for a wide slot."""
    a, b = _ab(w, h)
    n = np.arange(1, nterm, 2)
    return 1 - 192 * b / (np.pi ** 5 * a) * np.sum(np.tanh(n * np.pi * a / (2 * b)) / n ** 5)


def gradient_for_flow(w, h, Q, mu):
    return 12 * mu * Q / (w * h ** 3 * shape_factor(w, h))


def resistance_per_length(w, h, mu):
    """Hydraulic resistance per unit length, Pa s / m^4."""
    return 12 * mu / (w * h ** 3 * shape_factor(w, h))


def floor_shear(w, h, Q, mu, y, nterm=401):
    """Wall shear stress (Pa) on the floor at lateral positions y (measured from the duct centre)."""
    a, b = _ab(w, h)
    G = gradient_for_flow(w, h, Q, mu)
    y = np.atleast_1d(np.asarray(y, float))
    s = np.zeros_like(y)
    for k in range(1, nterm, 2):
        c = (-1) ** ((k - 1) // 2)
        s += c * (1 - _coshratio(k * np.pi * y / (2 * b), k * np.pi * a / (2 * b))) * (k * np.pi / (2 * b)) * np.sin(k * np.pi / 2) / k ** 3
    return 16 * G * b ** 2 / (np.pi ** 3) * s          # mu * du/dz, mu cancels


def velocity(w, h, Q, mu, y, z, nterm=201):
    """Axial velocity u(y, z) with y in [-w/2, w/2], z in [-h/2, h/2]."""
    a, b = _ab(w, h)
    G = gradient_for_flow(w, h, Q, mu)
    Y, Z = np.meshgrid(y, z)
    s = np.zeros_like(Y)
    for k in range(1, nterm, 2):
        c = (-1) ** ((k - 1) // 2)
        s += c * (1 - _coshratio(k * np.pi * Y / (2 * b), k * np.pi * a / (2 * b))) * np.cos(k * np.pi * Z / (2 * b)) / k ** 3
    return 16 * G * b ** 2 / (mu * np.pi ** 3) * s


def summary(w, h, Q, mu, patch_half_width):
    """Numbers used in the validation: floor-centre shear, patch-averaged shear, parallel-plate estimate."""
    ys = np.linspace(-patch_half_width, patch_half_width, 401)
    tau = floor_shear(w, h, Q, mu, ys)
    return dict(
        phi=float(shape_factor(w, h)),
        R_per_mm_Pa_s_m3=float(resistance_per_length(w, h, mu) * 1e-3),
        dp_per_mm_Pa=float(gradient_for_flow(w, h, Q, mu) * 1e-3),
        tau_floor_centre_dyn=float(floor_shear(w, h, Q, mu, 0.0)[0] * 10),
        tau_patch_avg_dyn=float(_trapz(tau, ys) / (ys[-1] - ys[0]) * 10),
        tau_parallel_plate_dyn=float(6 * mu * Q / (w * h ** 2) * 10),
    )
