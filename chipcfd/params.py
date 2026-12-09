"""All model parameters in one place (SI units unless the name says otherwise).

Geometry follows the MIMETAS OrganoPlate 3-lane 40 specification sheet and the MIMETAS layout drawing:
perfusion lanes 300 x 220 um, gel (ECM) lane 350 x 220 um, phaseguides 100 um wide x 55 um high between the lanes,
contact window 2.2 mm (window width 300 + 100 + 350 + 100 + 300 = 1150 um), lane ends on a 3 x 3 well grid (4.5 mm pitch).
The hole size at the lane ends (0.8 mm) is not in the specification; it is an assumption with little effect on the flow.
"""
from dataclasses import dataclass, field, asdict


@dataclass
class Geometry:
    w_perf_mm: float = 0.300        # perfusion lane width
    w_gel_mm: float = 0.350         # gel lane width
    w_pg_mm: float = 0.100          # phaseguide strip width (gel above a ridge)
    h_mm: float = 0.220             # channel height
    h_pg_ridge_mm: float = 0.055    # phaseguide ridge height
    window_mm: float = 2.2          # contact window length
    pitch_mm: float = 4.5           # well pitch (lane ends at the well centres)
    d_end_mm: float = 0.8           # round lane ends (assumption)
    h_hole_mm: float = 0.6          # hole from the lane end up to the well (assumption)

    @property
    def y_wall_mm(self):            # perfusion-lane wall on the gel side, in the window
        return self.w_gel_mm / 2 + self.w_pg_mm

    @property
    def y_centre_mm(self):          # perfusion-lane centreline in the window
        return self.y_wall_mm + self.w_perf_mm / 2

    @property
    def h_pg_gel_mm(self):          # gel thickness above the phaseguide ridge
        return self.h_mm - self.h_pg_ridge_mm


@dataclass
class Fluid:
    rho: float = 1007.0             # culture medium, kg/m3
    mu: float = 0.75e-3             # Pa s at 37 C


@dataclass
class Gel:
    k: float = 1e-13                # Darcy permeability of the gel, m2 (collagen-type; range 1e-14 .. 1e-12)


@dataclass
class Operating:
    q_top_uL_min: float = 26.0      # top (vascular) lane, set by the inlet capillary
    q_bot_uL_min: float = 2.0       # bottom lane
    p_out_top_Pa: float = 0.0       # outlet pressures (gauge)
    p_out_bot_Pa: float = 0.0


@dataclass
class Lid:
    """V2 pressure lid: one 65 um capillary per inlet, one 250 um pin per outlet (both 12.75 mm long)."""
    r_cap_m: float = 32.5e-6
    l_cap_m: float = 12.75e-3
    r_out_m: float = 125e-6
    l_out_m: float = 12.75e-3


@dataclass
class Params:
    geom: Geometry = field(default_factory=Geometry)
    fluid: Fluid = field(default_factory=Fluid)
    gel: Gel = field(default_factory=Gel)
    op: Operating = field(default_factory=Operating)
    lid: Lid = field(default_factory=Lid)

    def as_dict(self):
        return asdict(self)


UL_MIN = 1e-9 / 60.0                 # 1 uL/min in m3/s
DYN_CM2 = 0.1                        # 1 dyn/cm2 in Pa


# ---------------------------------------------------------------------------------------------------------------------
# Dextran transport study (chipcfd/dextran.py, transport.py, particles.py). Kept separate from Params so that the
# flow demo and its reference results are unchanged. Every value carries its status:
#   PAPER       taken from the paper (none yet: the methods section was not available when this was written)
#   LITERATURE  from the cited source           MEASURED  measured on the actual system
#   ASSUMPTION  a stated default; replace it with the paper's value and rerun
# ---------------------------------------------------------------------------------------------------------------------
@dataclass
class Assay:
    T_C: float = 37.0               # assay / imaging temperature, C                       ASSUMPTION (incubator value)
    pH_lumen: float = 7.4           # medium pH during imaging                             ASSUMPTION
    pH_gel: float = 7.4             #                                                      ASSUMPTION
    c0_mg_mL: float = 0.1           # dextran in the dosing medium                         ASSUMPTION (Wevers et al. 2018 used 0.1)
    t_end_min: float = 30.0         # assay duration                                       ASSUMPTION
    dt_image_min: float = 1.0       # imaging interval                                     ASSUMPTION
    fit_window_min: tuple = (0.0, 30.0)   # window of the linear fit that gives Papp      ASSUMPTION
    vol_donor_in_uL: float = 40.0   # lumen inlet well                                     ASSUMPTION (Wevers et al. 2018)
    vol_donor_out_uL: float = 30.0  # lumen outlet well                                    ASSUMPTION (Wevers et al. 2018)
    vol_basal_uL: float = 20.0      # each well of the opposite lane                       ASSUMPTION (Wevers et al. 2018)
    well_side_mm: float = 3.6       # square well of the 384-well top plate                ASSUMPTION (same as cad/make_geometry.py)
    rocker_deg: float = 0.0         # 0 = static assay (plate on the microscope)           ASSUMPTION
    rocker_interval_min: float = 8.0
    mu_medium_rel: float = 1.085    # medium viscosity / water at T (0.75 / 0.6913 mPa s)  ASSUMPTION (existing model value)
    imaging: str = "widefield"      # depth-integrated signal                              ASSUMPTION
    interface_mm2: float = 0.363    # A in Papp: flat gel face 2.2 mm x 0.165 mm           ASSUMPTION (MIMETAS sheet: 0.57, bulged)


@dataclass
class GelTransport:
    c_mg_mL: float = 7.38           # collagen I in the gel                                PAPER (confirmed by the authors)
    vbar_mL_g: float = 0.73         # partial specific volume of collagen                  LITERATURE (typical protein value) / ASSUMPTION
    k: float = 1e-13                # Darcy permeability, m2                               ASSUMPTION (see METHODS_DEXTRAN, range 3e-14..1e-12)
    fibre_radius_nm: float = 100.0  # Avendano et al. 2020: 98.5 nm (3 mg/mL), 105 nm (6)  LITERATURE (other gel recipe)
    hindrance: float = None         # D_gel/D0; None = Ogston et al. (1973) fibre model    LITERATURE / ASSUMPTION
    partition: float = 1.0          # c_gel / c_medium at equilibrium                      ASSUMPTION (inert solute)


@dataclass
class Monolayer:
    present: bool = True
    Pe_10k_m_s: float = 1e-8        # diffusive permeability to the 10 kDa mode (1e-6 cm/s) ASSUMPTION: NOT fitted, no data yet
    selectivity: float = 0.0        # Pe ~ D0^(1+selectivity); 0 = no size selection        ASSUMPTION
    Lp_m_s_Pa: float = 1e-11        # hydraulic conductivity (about 1e-7 cm/s/cmH2O)         ASSUMPTION (order of cultured endothelium)
    sigma: float = 0.05             # reflection coefficient (osmotic = filtration)          ASSUMPTION


@dataclass
class Tracer:
    w_free: float = 0.0             # fraction of the fluorescence carried by free dye     ASSUMPTION (CoA not available); sweep 0..5 %
    n_classes: int = 7              # size classes per dextran
    signal: str = "mass"            # "mass": dyes ~ glucose units; "number": one dye per chain   ASSUMPTION
    label_3k: str = "fluorescein"   # pH-sensitive label assumed for the worst case        ASSUMPTION (catalogue number missing)
    label_10k: str = "fluorescein"


@dataclass
class DextranParams:
    assay: Assay = field(default_factory=Assay)
    gel: GelTransport = field(default_factory=GelTransport)
    mono: Monolayer = field(default_factory=Monolayer)
    tracer: Tracer = field(default_factory=Tracer)

    def as_dict(self):
        return asdict(self)
