"""Unblinding script for published Réunion flaperon barnacle records (RUN ONLY AFTER GATES 1-3 PASS).

Evaluates:
  1. Target 1: Al-Qattan et al. (2023) specimen A2-G1 (~154-day late-colonizing Lepas anatifera:
     ~27°C -> ~24.5°C cooling into Réunion on 2015-07-29), plus endpoint & age sensitivity grid.
  2. Target 2: ATSB Appendix F / De Deckker (2016) extended-drift flaperon barnacle thermal sequence
     (24°C -> 18°C -> 25°C across austral autumn 2014 -> winter 2014 -> 2015), plus T_min sensitivity.
  3. Target 3: Joint two-generation posterior (A2-G1 + Extended-Drift) and calibration-offset sensitivity.
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy.special import logsumexp

from .models import (
    BarnacleRecord,
    ForwardLagrangianModel,
    HierarchicalIsotopeModel,
    ThermalEnvelopeModel,
    summarize_posterior,
)
from .physics import CANDIDATE_LATS, d18o_from_sst_killingley


def build_a2g1_record(
    t_start: float = 27.0,
    t_end: float = 24.5,
    age_days: int = 154,
    cal_shift_c: float = 0.0,
    n_pts: int = 20,
    label: str = "A2-G1_nominal",
) -> BarnacleRecord:
    """Published-summary reconstruction of Al-Qattan et al. (2023) A2-G1 (~154d, 27°C -> 24.5°C)."""
    u = np.linspace(0.02, 0.98, n_pts)
    # Smooth late-summer-to-winter cooling curve along drift into Réunion (late Feb -> late Jul 2015)
    sst_curve = t_start + (t_end - t_start) * (0.5 * (1.0 - np.cos(np.pi * u)))
    d18o_c = d18o_from_sst_killingley(sst_curve, 0.45, cal_offset_c=cal_shift_c)
    return BarnacleRecord(
        u_frac=u,
        d18o_c=d18o_c,
        nominal_age_days=age_days,
        age_sigma_days=25.0,
        sigma_d18o=0.12,
        assumed_d18o_w=0.45,
        label=label,
    )


def build_extended_drift_record(
    t_start: float = 24.0,
    t_min: float = 18.0,
    t_end: float = 25.0,
    age_days: int = 450,
    cal_shift_c: float = 0.0,
    n_pts: int = 28,
    label: str = "ATSB_DeDeckker_24_18_25",
) -> BarnacleRecord:
    """Published-summary reconstruction of ATSB Appendix F / De Deckker (2016) 24°C -> 18°C -> 25°C."""
    u = np.linspace(0.02, 0.98, n_pts)
    # Piecewise smooth trajectory: initial 24°C (u=0), winter trough 18°C (u~0.35), warm peak ~26.5°C (u~0.75), Réunion 25°C (u=1)
    knots_u = np.array([0.0, 0.35, 0.78, 1.0])
    knots_t = np.array([t_start, t_min, max(t_end + 1.2, 25.5), t_end])
    # Cosine-interpolated smooth curve through knots
    sst_curve = np.zeros_like(u)
    for i in range(len(knots_u) - 1):
        mask = (u >= knots_u[i]) & (u <= knots_u[i + 1])
        s = (u[mask] - knots_u[i]) / (knots_u[i + 1] - knots_u[i])
        sst_curve[mask] = knots_t[i] + (knots_t[i + 1] - knots_t[i]) * 0.5 * (1.0 - np.cos(np.pi * s))
    d18o_c = d18o_from_sst_killingley(sst_curve, 0.45, cal_offset_c=cal_shift_c)
    return BarnacleRecord(
        u_frac=u,
        d18o_c=d18o_c,
        nominal_age_days=age_days,
        age_sigma_days=30.0,
        sigma_d18o=0.14,
        assumed_d18o_w=0.45,
        label=label,
    )


def _pack(res) -> dict:
    return {
        "model": res.model_name,
        "mean_lat": round(res.mean_lat, 3),
        "sd_lat": round(res.sd_lat, 3),
        "map_lat": round(res.map_lat, 2),
        "ci90": [round(res.ci90_low, 2), round(res.ci90_high, 2)],
        "p_north_of_30S": round(float(np.sum(res.posterior[res.lats > -30.0])), 4),
        "p_30S_to_36S": round(float(np.sum(res.posterior[(res.lats <= -30.0) & (res.lats >= -36.0)])), 4),
        "p_south_of_36S": round(float(np.sum(res.posterior[res.lats < -36.0])), 4),
        "log_evidence": round(res.log_evidence, 3),
        "best_rmse": round(res.best_rmse, 4),
    }


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    res_dir = root / "results"
    ctrl_path = res_dir / "controls_summary.json"
    if not ctrl_path.exists():
        raise RuntimeError("BLINDING GATE VIOLATION: controls_summary.json not found. Run src.controls first!")
    ctrl = json.loads(ctrl_path.read_text())
    passing = [m for m, d in ctrl["models"].items() if d["gates"]["all_pass"]]
    print(f"Pre-unblinding gate check: passing models = {passing}", flush=True)
    if not passing:
        raise RuntimeError("BLINDING GATE VIOLATION: No model passed all pre-registered Gates 1-3!")

    ens = dict(np.load(res_dir / "ensemble_lagrangian.npz"))
    cor = dict(np.load(res_dir / "corridors_nonparam.npz"))
    ma = ForwardLagrangianModel(ens)
    mb = ThermalEnvelopeModel(cor)
    mc = HierarchicalIsotopeModel(ens)

    out: dict = {"passing_models": passing, "targets": {}, "sensitivity": {}}

    # Target 1: A2-G1 nominal
    rec_a2g1 = build_a2g1_record()
    res_a2g1 = {k: m.invert(rec_a2g1) for k, m in (("A", ma), ("B", mb), ("C", mc))}
    out["targets"]["A2_G1_AlQattan2023_154d"] = {k: _pack(v) for k, v in res_a2g1.items()}

    # Target 2: ATSB / De Deckker 24 -> 18 -> 25°C extended drift
    rec_ext = build_extended_drift_record()
    res_ext = {k: m.invert(rec_ext) for k, m in (("A", ma), ("B", mb), ("C", mc))}
    out["targets"]["Extended_ATSB_DeDeckker_24_18_25"] = {k: _pack(v) for k, v in res_ext.items()}

    # Target 3: Joint two-generation posterior (A2-G1 + Extended-Drift)
    joint_out = {}
    for k in ("A", "B", "C"):
        ll_joint = res_a2g1[k].log_lik + res_ext[k].log_lik
        j_res = summarize_posterior(f"Joint_{k}", CANDIDATE_LATS, ll_joint, 0.5 * (res_a2g1[k].best_rmse + res_ext[k].best_rmse))
        joint_out[k] = _pack(j_res)
    out["targets"]["Joint_A2G1_plus_Extended"] = joint_out

    # Sensitivity sweeps (Model C primary + Model A comparison)
    a2g1_sens = {}
    for t_s in (26.0, 27.0, 28.0):
        for age in (135, 154, 175):
            r = build_a2g1_record(t_start=t_s, age_days=age)
            a2g1_sens[f"Tstart{t_s:.0f}_age{age}d"] = _pack(mc.invert(r))
    out["sensitivity"]["A2_G1_grid_ModelC"] = a2g1_sens

    ext_sens = {}
    for t_min in (16.5, 18.0, 19.5, 21.0):
        for age in (400, 450, 480):
            r = build_extended_drift_record(t_min=t_min, age_days=age)
            ext_sens[f"Tmin{t_min:.1f}_age{age}d"] = _pack(mc.invert(r))
    out["sensitivity"]["Extended_Tmin_grid_ModelC"] = ext_sens

    cal_sens = {}
    for shift in (-1.0, -0.5, 0.0, 0.5, 1.0):
        r = build_extended_drift_record(cal_shift_c=shift)
        cal_sens[f"cal_shift_{shift:+.1f}C"] = {
            "Model_A": _pack(ma.invert(r)),
            "Model_C": _pack(mc.invert(r)),
        }
    out["sensitivity"]["Calibration_Offset_Extended"] = cal_sens

    # Climatology-only vs OISST-with-anomalies sensitivity on Model A
    ma_clim = ForwardLagrangianModel(ens, use_anomalies=False)
    out["sensitivity"]["ModelA_Climatology_vs_Anomalies"] = {
        "A2_G1_with_anom": _pack(res_a2g1["A"]),
        "A2_G1_clim_only": _pack(ma_clim.invert(rec_a2g1)),
        "Extended_with_anom": _pack(res_ext["A"]),
        "Extended_clim_only": _pack(ma_clim.invert(rec_ext)),
    }

    out_path = res_dir / "unblinded_posteriors.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path}")
    for tname, tdict in out["targets"].items():
        print(f"\n=== {tname} ===")
        for k, d in tdict.items():
            print(
                f"  Model {k}: mean={d['mean_lat']:.2f}° ± {d['sd_lat']:.2f}°, MAP={d['map_lat']:.1f}°, "
                f"90%CI=[{d['ci90'][0]:.1f}°, {d['ci90'][1]:.1f}°], "
                f"P(>30°S)={d['p_north_of_30S']:.3f}, P(30-36°S)={d['p_30S_to_36S']:.3f}, P(<36°S)={d['p_south_of_36S']:.3f}, "
                f"logZ={d['log_evidence']:.2f}, rmse={d['best_rmse']:.3f}"
            )


if __name__ == "__main__":
    main()
