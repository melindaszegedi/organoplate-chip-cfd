"""Lumped hydraulic network of the V2 pressure lid feeding one chip.

    gas supply --[ capillary pin R_cap ]-- inlet well --[ chip lane ]-- outlet well --[ outlet pin R_out ]-- outlet compartment

The capillary (65 um bore, 12.75 mm) dominates, so it fixes the flow; the chip and the outlet pin set the pressures
seen by the gel. Poiseuille resistance of a round bore: R = 8 mu L / (pi r^4).
"""
import math

from .params import Params, UL_MIN


def poiseuille(mu, r, L):
    return 8 * mu * L / (math.pi * r ** 4)


def analyse(p: Params, chip, dcross_dp_out, dtrans_dp_out):
    """chip: plan-view results at the operating point (outlets at 0 Pa).
    dcross_dp_out, dtrans_dp_out: change of gel cross-flow (uL/min per Pa) and transmural pressure (Pa per Pa) when
    the top-lane outlet pressure is raised relative to the bottom one (from a second plan-view solve; the model is linear)."""
    mu = p.fluid.mu
    R_cap = poiseuille(mu, p.lid.r_cap_m, p.lid.l_cap_m)
    R_out = poiseuille(mu, p.lid.r_out_m, p.lid.l_out_m)
    out = dict(R_cap_Pa_s_m3=R_cap, R_out_Pa_s_m3=R_out)
    lanes = {}
    for lane, q_uL in (("top", p.op.q_top_uL_min), ("bot", p.op.q_bot_uL_min)):
        Q = q_uL * UL_MIN
        dp_cap = Q * R_cap
        dp_chip = chip[f"p_in_{lane}_Pa"]
        dp_out = Q * R_out
        lanes[lane] = dict(q_uL_min=q_uL, dp_capillary_Pa=dp_cap, dp_chip_Pa=dp_chip, dp_outlet_pin_Pa=dp_out,
                           supply_gauge_Pa=dp_cap + dp_chip + dp_out,
                           supply_gauge_mbar=(dp_cap + dp_chip + dp_out) / 100,
                           chip_share_percent=100 * dp_chip / (dp_cap + dp_chip + dp_out),
                           flow_change_per_Pa_supply_percent=100 / (dp_cap + dp_chip + dp_out))
    out["lanes"] = lanes
    bias = lanes["top"]["dp_outlet_pin_Pa"] - lanes["bot"]["dp_outlet_pin_Pa"]
    out["outlet_pin_bias_Pa"] = bias
    out["cross_without_compensation_uL_min"] = chip["cross_uL_min"] + dcross_dp_out * bias
    out["transmural_without_compensation_Pa"] = chip["transmural_Pa"] + dtrans_dp_out * bias
    out["cross_with_compensation_uL_min"] = chip["cross_uL_min"]
    out["compensation_top_minus_bottom_outlet_Pa"] = -bias
    out["dcross_dp_out_uL_min_per_Pa"] = dcross_dp_out
    out["dtrans_dp_out"] = dtrans_dp_out
    # outlet offset that stops all net flow through the gel
    out["zero_cross_offset_Pa"] = -chip["cross_uL_min"] / dcross_dp_out if dcross_dp_out else float("nan")
    return out
