"""Species properties for the dextran study, each with its source (see docs/METHODS_DEXTRAN.md for the full table).

Units SI unless the name says otherwise. Nothing here is fitted.
"""
import math
from dataclasses import dataclass

import numpy as np

from .params import DextranParams

KB = 1.380649e-23        # J/K (exact, SI 2019)
RGAS = 8.314462618       # J/mol/K
G0 = 9.80665             # m/s2


def mu_water(T_C):
    """Viscosity of liquid water at 0.1 MPa, Pa s. IAPWS R12-08 (Huber et al. 2009), four-term correlation for
    253-383 K. Reproduces 0.8900 mPa s at 25 C and 0.6913 mPa s at 37 C (checked in verify_dextran.py)."""
    Ts = (T_C + 273.15) / 300.0
    return 1e-6 * (280.68 * Ts ** -1.9 + 511.45 * Ts ** -7.7 + 61.131 * Ts ** -19.6 + 0.45903 * Ts ** -40.0)


def stokes_einstein(Rh_m, T_C, mu=None):
    """D0 = kB T / (6 pi mu Rh) (Einstein 1905). mu defaults to water at T: serum raises the bulk viscosity but not
    one-to-one the diffusivity of a small tracer, so the medium viscosity is NOT used here (sensitivity only)."""
    return KB * (T_C + 273.15) / (6 * math.pi * (mu or mu_water(T_C)) * Rh_m)


def rh_dextran_m(M):
    """Hydrodynamic radius of dextran (m) from the molecular weight (g/mol): power law through the two Stokes radii
    of the Sigma-Aldrich FITC-dextran product information, 14 A at 4 kDa and 23 A at 10 kDa (LITERATURE). Below 4 kDa
    it is an extrapolation (ASSUMPTION). The alternative 0.33 M^0.463 A (attributed to Granath & Kvist 1967; citation
    not re-checked) gives 12 A at 2.2 kDa instead of 10 A; it is used as a sensitivity case."""
    n = math.log(23.0 / 14.0) / math.log(10000.0 / 4000.0)
    return 14e-10 * (np.asarray(M, float) / 4000.0) ** n


def rh_dextran_alt_m(M):
    return 0.33e-10 * np.asarray(M, float) ** 0.463


# free dye: fluorescein, M = 389 g/mol (disodium salt 376; the brief uses 389 for FITC). D = 4.25e-10 m2/s at 25 C
# (Culbertson, Jacobson & Ramsey 2002, Talanta 56:365; value quoted from memory - verify before publication).
FLUORESCEIN_M = 389.0
FLUORESCEIN_D25 = 4.25e-10
DS_ASSUMED = 0.01        # mol dye per mol glucose (ASSUMPTION; Sigma-Aldrich FITC-dextran range 0.003-0.02)


def d_fluorescein(T_C):
    return FLUORESCEIN_D25 * ((T_C + 273.15) / 298.15) * (mu_water(25.0) / mu_water(T_C))


# fluorescein brightness: dianion fraction x quantum yields (Sjoback et al. 1995: pKa3 6.43, QY 0.93 / 0.37)
def brightness(label, pH):
    if label != "fluorescein":
        return 1.0                                    # TRITC, Texas Red, Alexa: taken as pH-independent near pH 7
    f = 1.0 / (1.0 + 10 ** (6.43 - pH))
    return (f * 0.93 + (1 - f) * 0.37) / 0.93         # relative to the pure dianion (excitation change neglected)


def dianion_fraction(pH, pK=6.43):
    return 1.0 / (1.0 + 10 ** (pK - pH))


# molecular-weight distributions (mass-weighted, log-normal). 3 kDa: the Molecular Probes handbook states that
# "3000 MW" dextrans are predominantly 1 500-3 000 Da including the dye (LITERATURE); taken here as the 10th-90th
# mass percentiles (ASSUMPTION). 10 kDa: no range is published; the same relative width around 10 000 Da (ASSUMPTION).
MWD = {"3k": dict(lo=1500.0, hi=3000.0, nominal=3000.0), "10k": dict(lo=7071.0, hi=14142.0, nominal=10000.0)}
Z90 = 1.2815515655446004


@dataclass
class Species:
    name: str
    M: float            # g/mol
    Rh: float           # m
    D0: float           # m2/s, free solution at the assay temperature
    w_mass: float       # mass fraction of the tracer
    w_signal: float     # fraction of the fluorescence at equal concentration
    kind: str = "dextran"


def lognormal_classes(lo, hi, n):
    """n equal-mass classes of a log-normal mass distribution with 10th/90th percentiles lo/hi; returns class MWs."""
    mu, sg = 0.5 * (math.log(lo) + math.log(hi)), (math.log(hi) - math.log(lo)) / (2 * Z90)
    from statistics import NormalDist
    q = (np.arange(n) + 0.5) / n
    return np.array([math.exp(mu + sg * NormalDist().inv_cdf(x)) for x in q]), mu, sg


def make_species(which, dp: DextranParams = None, monodisperse=False, rh=rh_dextran_m, w_free=None, n=None):
    """Size classes of the '3k' or '10k' dextran plus, if w_free > 0, free fluorescein."""
    dp = dp or DextranParams()
    T, tr = dp.assay.T_C, dp.tracer
    w_free = tr.w_free if w_free is None else w_free
    d = MWD[which]
    Ms, mu, sg = lognormal_classes(d["lo"], d["hi"], n or tr.n_classes)
    if monodisperse:
        Ms = np.array([math.exp(mu)])                         # median of the mass distribution
    wm = np.full(len(Ms), 1.0 / len(Ms))
    ws = wm.copy() if tr.signal == "mass" else (wm / Ms) / (wm / Ms).sum()     # one dye per chain: signal ~ number
    out = [Species(f"{which}_{i}", float(M), float(rh(M)), float(stokes_einstein(rh(M), T)),
                   float(a * (1 - w_free)), float(b * (1 - w_free))) for i, (M, a, b) in enumerate(zip(Ms, wm, ws))]
    if w_free > 0:
        # w_free is the fraction of the FLUORESCENCE carried by free dye (what the readout sees). Per unit mass free
        # fluorescein is much brighter than the conjugate: (1/389) / (DS/162) = 42 for DS = 0.01 mol FITC per mol
        # glucose (Sigma-Aldrich range 0.003-0.02), so 1 % free dye by mass can carry about 30 % of the signal.
        # The mass fraction (needed only for the osmotic term) uses DS_ASSUMED.
        wm_free = w_free / (w_free + (1 - w_free) * (162.0 / DS_ASSUMED) / FLUORESCEIN_M)
        for sp_ in out:
            sp_.w_mass *= (1 - wm_free) / (1 - w_free)
        Rf = KB * (T + 273.15) / (6 * math.pi * mu_water(T) * d_fluorescein(T))
        out.append(Species("free_dye", FLUORESCEIN_M, float(Rf), float(d_fluorescein(T)), float(wm_free), float(w_free), "free"))
    return out


def number_average_M(species):
    w = np.array([s.w_mass for s in species]); M = np.array([s.M for s in species])
    return float(w.sum() / (w / M).sum())


def osmotic_pressure_Pa(c_kg_m3, Mn_g_mol, T_C):
    """van 't Hoff: Pi = (c / Mn) R T, with the number-average molecular weight."""
    return c_kg_m3 / (Mn_g_mol * 1e-3) * RGAS * (T_C + 273.15)


# ---- gel -------------------------------------------------------------------------------------------------------------
def gel_solid_fraction(dp: DextranParams):
    return dp.gel.c_mg_mL * dp.gel.vbar_mL_g * 1e-3


def ogston_hindrance(Rh_m, phi, rf_m):
    """D_gel/D0 = exp(-sqrt(phi) (1 + Rh/rf)): Ogston, Preston & Wells (1973) fibre-matrix model (citation classic,
    not re-checked). For 7.38 mg/mL it gives about 0.93, consistent with 0.96 at 2.1 mg/mL (Kihara et al. 2013)."""
    return np.exp(-np.sqrt(phi) * (1.0 + np.asarray(Rh_m) / rf_m))


def hindrance(Rh_m, dp: DextranParams):
    if dp.gel.hindrance is not None:
        return float(dp.gel.hindrance)
    return float(ogston_hindrance(Rh_m, gel_solid_fraction(dp), dp.gel.fibre_radius_nm * 1e-9))


def jackson_james_k(phi, a_m):
    """k = a^2 (3 / (20 phi)) (-ln phi - 0.931): Jackson & James (1986), random 3D fibre array, dilute limit."""
    return a_m ** 2 * 3.0 / (20.0 * phi) * (-math.log(phi) - 0.931)


def monolayer_Pe(sp: Species, dp: DextranParams, D0_ref):
    """Diffusive permeability of one class: Pe = Pe_10k (D0/D0_ref)^(1+selectivity). Free dye follows the same law."""
    return dp.mono.Pe_10k_m_s * (sp.D0 / D0_ref) ** (1.0 + dp.mono.selectivity)
