"""Quantitative numerical proofs and counterexamples for ASSUMPTIONS.md."""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from .models import (
    BarnacleRecord,
    ForwardLagrangianModel,
    HierarchicalIsotopeModel,
    simulate_lagrangian_ensemble,
)
from .physics import (
    CANDIDATE_LATS,
    REUNION_LAT,
    REUNION_LON,
    TOTAL_DRIFT_DAYS,
    OceanGrid,
    d18o_from_sst_killingley,
    d18o_from_sst_linear,
    map_shell_fraction_to_days,
    seventh_arc_lon,
    sst_from_d18o_killingley,
    sst_from_d18o_linear,
)


def run_assumptions_audit() -> dict:
    root = Path(__file__).resolve().parent.parent
    raw = root / "data" / "raw"
    res_dir = root / "results"
    res_dir.mkdir(parents=True, exist_ok=True)

    sio = OceanGrid.load(raw / "oisst_sio_20140308_20150729.npz", raw / "giss_d18o_sio.npz")
    ens_path = res_dir / "ensemble_lagrangian.npz"
    if ens_path.exists():
        ens = dict(np.load(ens_path))
    else:
        ens = simulate_lagrangian_ensemble(sio, CANDIDATE_LATS, n_members=200, seed=20140308)

    audit: dict = {}

    # 1. Seawater d18O_sw spatial gradient across SIO (NASA GISS LeGrande & Schmidt 2006)
    probe_lats = np.array([-26.0, -30.0, -34.5, -38.0, -40.0])
    probe_lons = seventh_arc_lon(probe_lats)
    w_arc = sio.sample_d18o_sw(probe_lats, probe_lons)
    w_reunion = float(sio.sample_d18o_sw(np.array([REUNION_LAT]), np.array([REUNION_LON]))[0])
    w_sio_min = float(np.nanmin(sio.d18o_sw))
    w_sio_max = float(np.nanmax(sio.d18o_sw))
    delta_w_40_to_reunion = float(w_reunion - w_arc[-1])
    delta_w_40_to_26 = float(w_arc[0] - w_arc[-1])
    audit["A1_seawater_d18o_gradient"] = {
        "arc_d18o_sw_permil": {f"{lat:.1f}S": round(float(v), 4) for lat, v in zip(-probe_lats, w_arc)},
        "reunion_d18o_sw_permil": round(w_reunion, 4),
        "sio_basin_min_permil": round(w_sio_min, 4),
        "sio_basin_max_permil": round(w_sio_max, 4),
        "sio_basin_span_permil": round(w_sio_max - w_sio_min, 4),
        "sio_basin_apparent_sst_error_c": round(4.37 * (w_sio_max - w_sio_min), 3),
        "delta_w_40S_to_Reunion_permil": round(delta_w_40_to_reunion, 4),
        "apparent_sst_bias_40S_to_Reunion_c": round(4.37 * delta_w_40_to_reunion, 3),
        "delta_w_40S_to_26S_permil": round(delta_w_40_to_26, 4),
        "apparent_sst_bias_40S_to_26S_c": round(4.37 * delta_w_40_to_26, 3),
    }

    # 2. Attachment delay sweep: how crash-latitude discriminability degrades with tau_delay
    # Use an independent held-out trajectory ensemble (distinct seed + perturbed eddy/windage)
    # to avoid in-sample trajectory leakage against `ens`.
    ma = ForwardLagrangianModel(ens)
    mc = HierarchicalIsotopeModel(ens)
    audit_lats = np.array([-26.0, -30.0, -34.5, -38.0], dtype=np.float64)
    heldout = simulate_lagrangian_ensemble(
        sio,
        lats_arc=audit_lats,
        n_members=30,
        seed=20140308 + 77777,
        eddy_sigma_deg=0.032,
        windage_scale=0.008,
    )
    rng = np.random.default_rng(12345)
    delays = [0, 30, 60, 120, 200, 300, 354]
    delay_stats = {}
    for tau in delays:
        age = TOTAL_DRIFT_DAYS - tau
        errs_c = []
        sds_c = []
        for li, true_lat in enumerate(audit_lats):
            for m in range(25):
                sst_m = heldout["sst"][li, m].astype(np.float64)
                w_m = heldout["d18o_sw"][li, m].astype(np.float64)
                u_frac = np.linspace(0.02, 0.98, 24)
                days_u = map_shell_fraction_to_days(sst_m[tau:], u_frac, t_attach=tau, q10=1.6)
                day_axis = np.arange(len(sst_m), dtype=np.float64)
                sst_u = np.interp(days_u, day_axis, sst_m)
                w_u = np.interp(days_u, day_axis, w_m)
                d18o_obs = d18o_from_sst_killingley(sst_u - 0.2, w_u) + rng.normal(0.0, 0.12, size=len(u_frac))
                rec = BarnacleRecord(u_frac=u_frac, d18o_c=d18o_obs, nominal_age_days=age, age_sigma_days=20.0)
                res = mc.invert(rec)
                errs_c.append(abs(res.mean_lat - true_lat))
                sds_c.append(res.sd_lat)
        delay_stats[f"delay_{tau}d_age_{age}d"] = {
            "mae_deg": round(float(np.mean(errs_c)), 3),
            "mean_post_sd_deg": round(float(np.mean(sds_c)), 3),
        }
    audit["A2_attachment_delay_degradation"] = delay_stats

    # 3. Temperature-dependent growth-rate nonlinearity (Q10 = 1.0 vs Q10 = 2.0)
    k38 = int(np.argmin(np.abs(CANDIDATE_LATS - (-38.0))))
    mean_sst_38 = np.mean(ens["sst"][k38], axis=0).astype(np.float64)
    u_test = np.linspace(0.0, 1.0, 101)
    days_q10_1 = map_shell_fraction_to_days(mean_sst_38, u_test, t_attach=0, q10=1.0)
    days_q10_2 = map_shell_fraction_to_days(mean_sst_38, u_test, t_attach=0, q10=2.0)
    day_axis = np.arange(len(mean_sst_38), dtype=np.float64)
    sst_q10_1 = np.interp(days_q10_1, day_axis, mean_sst_38)
    sst_q10_2 = np.interp(days_q10_2, day_axis, mean_sst_38)
    audit["A3_growth_rate_nonlinearity_38S"] = {
        "max_calendar_lag_days_q2_vs_q1": round(float(np.max(np.abs(days_q10_2 - days_q10_1))), 2),
        "mean_calendar_lag_days_q2_vs_q1": round(float(np.mean(np.abs(days_q10_2 - days_q10_1))), 2),
        "max_sst_mismatch_c": round(float(np.max(np.abs(sst_q10_2 - sst_q10_1))), 3),
        "rmse_sst_mismatch_c": round(float(np.sqrt(np.mean((sst_q10_2 - sst_q10_1) ** 2))), 3),
    }

    # 4. Sub-surface vs skin SST offset sensitivity & SIO meridional SST gradient
    # Compute 2014-03-08 (Day 0) and annual-mean meridional SST gradient along 7th Arc (25°S to 40°S)
    arc_lons = seventh_arc_lon(CANDIDATE_LATS)
    sst_day0, _ = sio.sample_sst(np.zeros(len(CANDIDATE_LATS), dtype=np.int64), CANDIDATE_LATS, arc_lons)
    grad_day0_c_per_deg = float(np.polyfit(CANDIDATE_LATS, sst_day0, 1)[0])
    # Test naive Model A vs nuisance-marginalized Model C under a -0.5°C sub-surface offset at 34.5°S
    # using the independent held-out ensemble (li34 = index of -34.5°S in audit_lats).
    li34 = int(np.argmin(np.abs(audit_lats - (-34.5))))
    shifts_a, shifts_c = [], []
    for m in range(30):
        sst_m = heldout["sst"][li34, m].astype(np.float64)
        w_m = heldout["d18o_sw"][li34, m].astype(np.float64)
        u_frac = np.linspace(0.02, 0.98, 28)
        idx = np.rint(30 + u_frac * (TOTAL_DRIFT_DAYS - 30)).astype(np.int64)
        d0 = d18o_from_sst_killingley(sst_m[idx], w_m[idx])
        d_sub = d18o_from_sst_killingley(sst_m[idx] - 0.5, w_m[idx])
        r0 = BarnacleRecord(u_frac=u_frac, d18o_c=d0, nominal_age_days=TOTAL_DRIFT_DAYS - 30)
        r_sub = BarnacleRecord(u_frac=u_frac, d18o_c=d_sub, nominal_age_days=TOTAL_DRIFT_DAYS - 30)
        shifts_a.append(ma.invert(r_sub).mean_lat - ma.invert(r0).mean_lat)
        shifts_c.append(mc.invert(r_sub).mean_lat - mc.invert(r0).mean_lat)
    audit["A4_subsurface_sst_offset"] = {
        "arc7_day0_sst_25S_c": round(float(sst_day0[-1]), 2),
        "arc7_day0_sst_40S_c": round(float(sst_day0[0]), 2),
        "arc7_meridional_gradient_c_per_deg": round(grad_day0_c_per_deg, 3),
        "naive_modelA_lat_shift_for_minus0p5C_deg": round(float(np.mean(shifts_a)), 3),
        "hierarchical_modelC_lat_shift_for_minus0p5C_deg": round(float(np.mean(shifts_c)), 3),
    }

    # 5. 2014-2015 OISST anomaly magnitude vs 1971-2000 climatology
    anom_traj = ens["anom"].astype(np.float64)
    audit["A5_oisst_2014_2015_anomalies"] = {
        "mean_anom_c": round(float(np.mean(anom_traj)), 3),
        "std_anom_c": round(float(np.std(anom_traj)), 3),
        "p05_anom_c": round(float(np.quantile(anom_traj, 0.05)), 3),
        "p95_anom_c": round(float(np.quantile(anom_traj, 0.95)), 3),
        "max_abs_anom_c": round(float(np.max(np.abs(anom_traj))), 3),
    }

    # 6. Quadratic Killingley (1982) vs linearized Al-Qattan (2023) equation difference over 14-28°C
    t_grid = np.linspace(14.0, 28.0, 141)
    d_quad = d18o_from_sst_killingley(t_grid, 0.40)
    t_lin_from_quad = sst_from_d18o_linear(d_quad, 0.40)
    audit["A6_quadratic_vs_linear_equation"] = {
        "max_diff_14_to_28C_c": round(float(np.max(np.abs(t_lin_from_quad - t_grid))), 3),
        "diff_at_18C_c": round(float(sst_from_d18o_linear(d18o_from_sst_killingley(18.0, 0.40), 0.40) - 18.0), 3),
        "diff_at_25C_c": round(float(sst_from_d18o_linear(d18o_from_sst_killingley(25.0, 0.40), 0.40) - 25.0), 3),
    }

    out_path = res_dir / "assumptions_audit.json"
    out_path.write_text(json.dumps(audit, indent=2))
    print(json.dumps(audit, indent=2))
    return audit


if __name__ == "__main__":
    run_assumptions_audit()
