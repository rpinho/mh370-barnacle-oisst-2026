"""Pre-unblinding 4,000-trial synthetic injection & null control benchmark (Models A, B, C)."""
from __future__ import annotations

import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from .models import (
    BarnacleRecord,
    ForwardLagrangianModel,
    HierarchicalIsotopeModel,
    ThermalEnvelopeModel,
    simulate_lagrangian_ensemble,
    simulate_nonparametric_corridors,
)
from .physics import (
    CANDIDATE_LATS,
    TOTAL_DRIFT_DAYS,
    OceanGrid,
    d18o_from_sst_killingley,
    map_shell_fraction_to_days,
    seventh_arc_lon,
)

PLANTED_LATS = [-26.0, -30.0, -34.5, -38.0]


def _auroc(pos_scores: np.ndarray, neg_scores: np.ndarray) -> float:
    """Exact Mann-Whitney AUROC (higher score = positive/matched SIO)."""
    p = np.asarray(pos_scores, dtype=np.float64)
    n = np.asarray(neg_scores, dtype=np.float64)
    all_v = np.concatenate([p, n])
    labels = np.concatenate([np.ones(len(p)), np.zeros(len(n))])
    order = np.argsort(all_v)
    ranks = np.empty_like(order, dtype=np.float64)
    # Average ranks for ties
    sorted_v = all_v[order]
    i = 0
    while i < len(sorted_v):
        j = i
        while j + 1 < len(sorted_v) and sorted_v[j + 1] == sorted_v[i]:
            j += 1
        avg_r = 0.5 * (i + j) + 1.0
        ranks[order[i : j + 1]] = avg_r
        i = j + 1
    r_pos = np.sum(ranks[labels == 1.0])
    return float((r_pos - len(p) * (len(p) + 1) / 2.0) / (len(p) * len(n)))


def generate_planted_injections(
    sio_grid: OceanGrid,
    n_per_lat_regime: int = 250,
    seed: int = 99991,
) -> list[dict]:
    """Generate 2,000 independent synthetic barnacle shells (500 per planted latitude: 250 full + 250 short).

    Uses an independent held-out trajectory generator (different seed, perturbed eddy/windage,
    exact von Bertalanffy Q10 growth, true GISS d18O_sw + salinity/subsurface/analytical noise)
    to avoid any inverse crime.
    """
    rng = np.random.default_rng(seed)
    planted_arr = np.array(PLANTED_LATS, dtype=np.float64)
    # Independent held-out trajectory ensemble (different seed & slightly higher eddy/windage)
    heldout = simulate_lagrangian_ensemble(
        sio_grid,
        lats_arc=planted_arr,
        n_members=n_per_lat_regime * 2,
        seed=seed + 17,
        eddy_sigma_deg=0.032,
        windage_scale=0.008,
    )

    records: list[dict] = []
    for li, true_lat in enumerate(PLANTED_LATS):
        for regime in ("full_drift", "short_154d"):
            offset = 0 if regime == "full_drift" else n_per_lat_regime
            for j in range(n_per_lat_regime):
                m_idx = offset + j
                sst_day = heldout["sst"][li, m_idx].astype(np.float64)
                w_day = heldout["d18o_sw"][li, m_idx].astype(np.float64)
                if regime == "full_drift":
                    true_age = int(rng.integers(420, 491))
                    nom_age = int(np.clip(true_age + rng.normal(0.0, 15.0), 360, 500))
                    n_pts = 28
                else:
                    true_age = int(np.clip(154 + rng.normal(0.0, 10.0), 120, 190))
                    nom_age = 154
                    n_pts = 20

                t_att = TOTAL_DRIFT_DAYS - true_age
                u_frac = np.linspace(0.02, 0.98, n_pts)
                q10_true = float(rng.uniform(1.2, 2.0))
                days_u = map_shell_fraction_to_days(sst_day[t_att:], u_frac, t_attach=t_att, q10=q10_true)
                day_axis = np.arange(len(sst_day), dtype=np.float64)
                sst_u = np.interp(days_u, day_axis, sst_day)
                w_u = np.interp(days_u, day_axis, w_day)

                # Physical nuisances: sub-surface offset, salinity d18O_w shift, analytical noise
                sub_offset = float(rng.normal(-0.20, 0.25))
                w_shift = float(rng.normal(0.0, 0.12))
                d18o_clean = d18o_from_sst_killingley(sst_u + sub_offset, w_u + w_shift)
                d18o_obs = d18o_clean + rng.normal(0.0, 0.12, size=n_pts)

                rec = BarnacleRecord(
                    u_frac=u_frac,
                    d18o_c=d18o_obs,
                    nominal_age_days=nom_age,
                    age_sigma_days=25.0,
                    sigma_d18o=0.12,
                    assumed_d18o_w=0.45,
                    label=f"inj_{regime}_{true_lat:.1f}_{j}",
                )
                records.append({"kind": "injection", "regime": regime, "true_lat": true_lat, "rec": rec})
    return records


def generate_null_controls(
    sio_grid: OceanGrid,
    natl_grid: OceanGrid,
    n_scrambled: int = 1000,
    n_wrong_ocean: int = 1000,
    seed: int = 77771,
) -> list[dict]:
    """Generate 1,000 scrambled-season SIO nulls + 1,000 wrong-ocean North Atlantic nulls."""
    rng = np.random.default_rng(seed)
    records: list[dict] = []

    # 1) Scrambled-season SIO nulls: real SIO trajectories with circularly phase-shifted OISST days
    planted_arr = np.array(PLANTED_LATS, dtype=np.float64)
    sio_base = simulate_lagrangian_ensemble(
        sio_grid, lats_arc=planted_arr, n_members=n_scrambled // 4, seed=seed + 3, eddy_sigma_deg=0.032, windage_scale=0.008
    )
    n_days = sio_grid.sst.shape[0]
    days = np.arange(n_days, dtype=np.int64)
    idx_sc = 0
    for li in range(4):
        for m in range(n_scrambled // 4):
            shift = int(rng.integers(120, 245))  # ~4-8 months phase shift (wrong season!)
            shifted_days = (days + shift) % n_days
            sst_sc, _ = sio_grid.sample_sst(shifted_days, sio_base["lat"][li, m], sio_base["lon"][li, m])
            w_sc = sio_base["d18o_sw"][li, m].astype(np.float64)
            true_age = int(rng.integers(420, 491))
            t_att = TOTAL_DRIFT_DAYS - true_age
            n_pts = 28
            u_frac = np.linspace(0.02, 0.98, n_pts)
            days_u = map_shell_fraction_to_days(sst_sc[t_att:], u_frac, t_attach=t_att, q10=1.6)
            day_axis = np.arange(n_days, dtype=np.float64)
            sst_u = np.interp(days_u, day_axis, sst_sc)
            w_u = np.interp(days_u, day_axis, w_sc)
            d18o_obs = d18o_from_sst_killingley(sst_u + rng.normal(-0.2, 0.25), w_u + rng.normal(0.0, 0.12)) + rng.normal(
                0.0, 0.12, size=n_pts
            )
            rec = BarnacleRecord(
                u_frac=u_frac,
                d18o_c=d18o_obs,
                nominal_age_days=true_age,
                age_sigma_days=25.0,
                sigma_d18o=0.12,
                assumed_d18o_w=0.45,
                label=f"null_scrambled_{idx_sc}",
            )
            records.append({"kind": "null_scrambled", "regime": "full_drift", "true_lat": np.nan, "rec": rec})
            idx_sc += 1

    # 2) Wrong-ocean nulls: North Atlantic subtropical gyre trajectories (25°N–40°N -> 21°N, 55°W) with OU eddies
    tau = days / float(TOTAL_DRIFT_DAYS)
    b1 = np.sin(np.pi * tau)
    ou_phi = np.exp(-1.0 / 14.0)
    ou_innov = np.sqrt(1.0 - ou_phi ** 2)
    for j in range(n_wrong_ocean):
        lat0 = float(rng.uniform(25.0, 40.0))
        lon0 = float(rng.uniform(-45.0, -15.0))
        # Generate OU eddy perturbations matching SIO physics (apples-to-apples)
        ev = np.zeros(n_days)
        eu = np.zeros(n_days)
        for t in range(1, n_days):
            ev[t] = ou_phi * ev[t - 1] + ou_innov * rng.normal(0.0, 0.032)
            eu[t] = ou_phi * eu[t - 1] + ou_innov * rng.normal(0.0, 0.032)
        lat_eddy = np.cumsum(ev) * np.sin(np.pi * tau)
        lon_eddy = np.cumsum(eu) * np.sin(np.pi * tau)
        lat_path = np.clip(lat0 + (21.1 - lat0) * tau + rng.normal(0.0, 2.5) * b1 + lat_eddy, 11.0, 44.0)
        lon_path = np.clip(lon0 + (-55.5 - lon0) * tau + rng.normal(0.0, 4.0) * b1 + lon_eddy, -74.0, -6.0)
        sst_na, _ = natl_grid.sample_sst(days, lat_path, lon_path)
        true_age = int(rng.integers(420, 491))
        t_att = TOTAL_DRIFT_DAYS - true_age
        n_pts = 28
        u_frac = np.linspace(0.02, 0.98, n_pts)
        days_u = map_shell_fraction_to_days(sst_na[t_att:], u_frac, t_attach=t_att, q10=1.6)
        day_axis = np.arange(n_days, dtype=np.float64)
        sst_u = np.interp(days_u, day_axis, sst_na)
        # Typical North Atlantic subtropical surface d18O_w ~ +0.85 ‰ (saltier than SIO)
        w_na = float(rng.normal(0.85, 0.15))
        d18o_obs = d18o_from_sst_killingley(sst_u + rng.normal(-0.2, 0.25), w_na) + rng.normal(0.0, 0.12, size=n_pts)
        rec = BarnacleRecord(
            u_frac=u_frac,
            d18o_c=d18o_obs,
            nominal_age_days=true_age,
            age_sigma_days=25.0,
            sigma_d18o=0.12,
            assumed_d18o_w=0.45,
            label=f"null_wrong_ocean_{j}",
        )
        records.append({"kind": "null_wrong_ocean", "regime": "full_drift", "true_lat": np.nan, "rec": rec})

    return records


# Worker globals for ProcessPoolExecutor
_MODELS: tuple[ForwardLagrangianModel, ThermalEnvelopeModel, HierarchicalIsotopeModel] | None = None


def _init_worker(ens_path: str, cor_path: str) -> None:
    global _MODELS
    ens = dict(np.load(ens_path))
    cor = dict(np.load(cor_path))
    _MODELS = (
        ForwardLagrangianModel(ens),
        ThermalEnvelopeModel(cor),
        HierarchicalIsotopeModel(ens),
    )


def _eval_chunk(chunk: list[dict]) -> list[dict]:
    assert _MODELS is not None
    ma, mb, mc = _MODELS
    out = []
    for item in chunk:
        rec = item["rec"]
        row = {
            "kind": item["kind"],
            "regime": item["regime"],
            "true_lat": item["true_lat"],
        }
        for key, mod in (("A", ma), ("B", mb), ("C", mc)):
            res = mod.invert(rec)
            row[key] = {
                "mean_lat": res.mean_lat,
                "sd_lat": res.sd_lat,
                "map_lat": res.map_lat,
                "ci90_low": res.ci90_low,
                "ci90_high": res.ci90_high,
                "log_evidence": res.log_evidence,
                "best_rmse": res.best_rmse,
            }
        out.append(row)
    return out


def summarize_controls(rows: list[dict]) -> dict:
    """Compute exact Gate 1, Gate 2, and Gate 3 metrics across Models A, B, C."""
    summary: dict = {"n_total": len(rows), "models": {}}

    for key, name in (("A", "Model_A_Lagrangian"), ("B", "Model_B_ThermalEnvelope"), ("C", "Model_C_Hierarchical")):
        m_out: dict = {}
        for regime in ("full_drift", "short_154d"):
            sub = [r for r in rows if r["kind"] == "injection" and r["regime"] == regime]
            true_l = np.array([r["true_lat"] for r in sub], dtype=np.float64)
            pred_l = np.array([r[key]["mean_lat"] for r in sub], dtype=np.float64)
            sd_l = np.array([r[key]["sd_lat"] for r in sub], dtype=np.float64)
            lo = np.array([r[key]["ci90_low"] for r in sub], dtype=np.float64)
            hi = np.array([r[key]["ci90_high"] for r in sub], dtype=np.float64)
            cov = float(np.mean((true_l >= lo) & (true_l <= hi)))
            err = pred_l - true_l

            # Pairwise discrimination (midpoint threshold between true latitudes)
            def pair_acc(lat1: float, lat2: float) -> float:
                mid = 0.5 * (lat1 + lat2)
                m1 = true_l == lat1
                m2 = true_l == lat2
                c1 = np.mean(pred_l[m1] > mid) if lat1 > lat2 else np.mean(pred_l[m1] < mid)
                c2 = np.mean(pred_l[m2] < mid) if lat1 > lat2 else np.mean(pred_l[m2] > mid)
                return float(0.5 * (c1 + c2))

            per_lat = {}
            for tl in PLANTED_LATS:
                mask = true_l == tl
                per_lat[f"{tl:.1f}"] = {
                    "mean_pred": float(np.mean(pred_l[mask])),
                    "mae": float(np.mean(np.abs(err[mask]))),
                    "mean_sd": float(np.mean(sd_l[mask])),
                    "ci90_cov": float(np.mean((true_l[mask] >= lo[mask]) & (true_l[mask] <= hi[mask]))),
                }

            m_out[regime] = {
                "n": len(sub),
                "mae_deg": float(np.mean(np.abs(err))),
                "bias_deg": float(np.mean(err)),
                "rmse_deg": float(np.sqrt(np.mean(err ** 2))),
                "mean_post_sd_deg": float(np.mean(sd_l)),
                "ci90_coverage": cov,
                "pair_acc_26_vs_34p5": pair_acc(-26.0, -34.5),
                "pair_acc_30_vs_38": pair_acc(-30.0, -38.0),
                "per_lat": per_lat,
            }

        # Null control rejection (calibrated at alpha=0.05 on full-drift SIO injections)
        inj_full = [r for r in rows if r["kind"] == "injection" and r["regime"] == "full_drift"]
        sc_null = [r for r in rows if r["kind"] == "null_scrambled"]
        wo_null = [r for r in rows if r["kind"] == "null_wrong_ocean"]

        ev_inj = np.array([r[key]["log_evidence"] for r in inj_full])
        ev_sc = np.array([r[key]["log_evidence"] for r in sc_null])
        ev_wo = np.array([r[key]["log_evidence"] for r in wo_null])

        rmse_inj = np.array([r[key]["best_rmse"] for r in inj_full])
        rmse_sc = np.array([r[key]["best_rmse"] for r in sc_null])
        rmse_wo = np.array([r[key]["best_rmse"] for r in wo_null])

        ev_thresh = float(np.quantile(ev_inj, 0.05))
        rmse_thresh = float(np.quantile(rmse_inj, 0.95))

        m_out["nulls"] = {
            "n_scrambled": len(sc_null),
            "n_wrong_ocean": len(wo_null),
            "log_evidence_alpha05_thresh": ev_thresh,
            "rmse_alpha05_thresh": rmse_thresh,
            "wrong_ocean_reject_rate_ev": float(np.mean(ev_wo < ev_thresh)),
            "wrong_ocean_reject_rate_rmse": float(np.mean(rmse_wo > rmse_thresh)),
            "scrambled_reject_rate_ev": float(np.mean(ev_sc < ev_thresh)),
            "scrambled_reject_rate_rmse": float(np.mean(rmse_sc > rmse_thresh)),
            "auroc_wrong_ocean_ev": _auroc(ev_inj, ev_wo),
            "auroc_scrambled_ev": _auroc(ev_inj, ev_sc),
            "auroc_scrambled_rmse": _auroc(-rmse_inj, -rmse_sc),
            "median_log_ev_inj": float(np.median(ev_inj)),
            "median_log_ev_scrambled": float(np.median(ev_sc)),
            "median_log_ev_wrong_ocean": float(np.median(ev_wo)),
        }

        # Gate pass checks from FREEZE.md
        g1 = (
            m_out["full_drift"]["mae_deg"] <= 2.5
            and 0.80 <= m_out["full_drift"]["ci90_coverage"] <= 0.98
            and m_out["full_drift"]["pair_acc_26_vs_34p5"] >= 0.80
            and m_out["full_drift"]["pair_acc_30_vs_38"] >= 0.80
        )
        g2 = m_out["short_154d"]["ci90_coverage"] >= 0.80
        g3 = (
            m_out["nulls"]["wrong_ocean_reject_rate_ev"] >= 0.90
            and m_out["nulls"]["auroc_scrambled_ev"] >= 0.85
        )
        m_out["gates"] = {"gate1_full_drift": g1, "gate2_short_honesty": g2, "gate3_nulls": g3, "all_pass": g1 and g2 and g3}
        summary["models"][name] = m_out

    return summary


def main(n_workers: int = 4) -> None:
    t0 = time.time()
    root = Path(__file__).resolve().parent.parent
    raw = root / "data" / "raw"
    res_dir = root / "results"
    res_dir.mkdir(parents=True, exist_ok=True)

    print("Loading NOAA OISST v2.1 (SIO + North Atlantic) and NASA GISS d18O_sw...", flush=True)
    sio = OceanGrid.load(raw / "oisst_sio_20140308_20150729.npz", raw / "giss_d18o_sio.npz")
    natl = OceanGrid.load(raw / "oisst_natl_20140308_20150729.npz")

    print("Simulating Model A/C Lagrangian ensemble (6,200 trajectories) and Model B corridors (12,400 paths)...", flush=True)
    ens = simulate_lagrangian_ensemble(sio, CANDIDATE_LATS, n_members=200, seed=20140308)
    cor = simulate_nonparametric_corridors(sio, CANDIDATE_LATS, n_corridors=400, seed=20150729)
    ens_path = res_dir / "ensemble_lagrangian.npz"
    cor_path = res_dir / "corridors_nonparam.npz"
    np.savez_compressed(ens_path, **ens)
    np.savez_compressed(cor_path, **cor)

    print("Generating 2,000 planted injections + 2,000 null controls...", flush=True)
    inj = generate_planted_injections(sio, n_per_lat_regime=250, seed=99991)
    nulls = generate_null_controls(sio, natl, n_scrambled=1000, n_wrong_ocean=1000, seed=77771)
    all_items = inj + nulls
    print(f"Total control trials: {len(all_items)} (running across {n_workers} workers)...", flush=True)

    chunks = [all_items[i::n_workers * 4] for i in range(n_workers * 4)]
    all_rows: list[dict] = []
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(str(ens_path), str(cor_path))) as ex:
        for done_i, res_chunk in enumerate(ex.map(_eval_chunk, chunks), 1):
            all_rows.extend(res_chunk)
            print(f"  Chunk {done_i}/{len(chunks)} complete ({len(all_rows)}/{len(all_items)} trials, {time.time() - t0:.1f}s)", flush=True)

    summary = summarize_controls(all_rows)
    summary["elapsed_sec"] = round(time.time() - t0, 2)
    out_json = res_dir / "controls_summary.json"
    out_json.write_text(json.dumps(summary, indent=2))
    print(f"\nSaved {out_json} in {summary['elapsed_sec']}s", flush=True)
    for mname, md in summary["models"].items():
        fd = md["full_drift"]
        sh = md["short_154d"]
        nu = md["nulls"]
        gt = md["gates"]
        print(
            f"\n[{mname}] GATES={gt['all_pass']} (G1={gt['gate1_full_drift']} G2={gt['gate2_short_honesty']} G3={gt['gate3_nulls']})\n"
            f"  Full-drift (N=1000): MAE={fd['mae_deg']:.2f}°, Cov90={fd['ci90_coverage']:.3f}, "
            f"SD={fd['mean_post_sd_deg']:.2f}°, Pair(26/34.5)={fd['pair_acc_26_vs_34p5']:.3f}, Pair(30/38)={fd['pair_acc_30_vs_38']:.3f}\n"
            f"  Short-154d (N=1000): MAE={sh['mae_deg']:.2f}°, Cov90={sh['ci90_coverage']:.3f}, SD={sh['mean_post_sd_deg']:.2f}°\n"
            f"  Nulls (N=2000): WrongOcean_Rej={nu['wrong_ocean_reject_rate_ev']:.3f} (AUROC={nu['auroc_wrong_ocean_ev']:.3f}), "
            f"Scrambled_Rej={nu['scrambled_reject_rate_ev']:.3f} (AUROC={nu['auroc_scrambled_ev']:.3f})"
        )


if __name__ == "__main__":
    main(n_workers=4)
