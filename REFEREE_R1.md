# Blind CLEAN_ROOM Referee Report — Round 1 (`REFEREE_R1.md`)

**Target Repository:** `rpinho/mh370-barnacle-oisst-2026 (pre-release commit e4c6c933)`
**Audited Commit:** `2156f0b33198c03c2d2b3f7078ca1efe13a6313c` (`HEAD`)
**Audit Date (UTC):** 2026-12-13
**Protocol:** `SWARM_IT_RULES.md` (strict blind CLEAN_ROOM audit; MH370 social embargo respected)

---

## VERDICT: MINOR REVISION

The core scientific findings, pre-registration hygiene, mathematical implementation of Model C's AR(1) + correlated-nuisance Cholesky likelihood, and bit-for-bit reproducibility (when NASA GISS is present) are strong. However, independent fresh-clone testing and adversarial stress tests on M4 uncovered **one silent reproducibility bug** (`-1.04°` posterior shift if `src/fetch_oisst.py` is run in a clean clone without manually fetching NASA GISS), **one quantified partial-inverse-crime sensitivity** (out-of-model drift coverage drops to `66.2%`), and **one in-sample leakage bug** in `src/assumptions_audit.py`. None overturn the headline qualitative conclusions, and all can be resolved cleanly in a short revision pass before GitHub + Zenodo release.

---

## 1. Git History & Pre-Registration Audit — **PASS**

- **Commit chronology verified:**
  1. `9815170` (`11:43:40 -0500`): Froze `FREEZE.md`, `.gitignore`, initial `STATUS.md`.
  2. `9bf0808` (`12:21:22 -0500`): Committed all `src/*`, `tests/test_barnacle_pipeline.py`, `ASSUMPTIONS.md`, `results/assumptions_audit.json`, and 4,000-trial `results/controls_summary.json` (Model C G1–G3 PASS; Models A & B FAIL).
  3. `1313d85` (`12:23:11 -0500`): Unblinded targets (`results/unblinded_posteriors.json`), added `GRIEF.md`, updated `STATUS.md`.
  4. `2156f0b` (`12:24:26 -0500`): Recorded fresh-clone rerun in `STATUS.md`.
- **Immutability verified:** `git diff 9815170..HEAD -- FREEZE.md` is empty; `git diff 9bf0808..HEAD -- src/ tests/` is empty. Blinding gate in `src/unblind_targets.py:101-108` enforces pre-unblinding control passage in code.

---

## 2. Independent Verification & Fresh-Clone Reproduction (M4)

All tests were executed in a clean `git clone` of commit `2156f0b` on M4 (`Python 3.12.13`, `pytest 9.2.0`), fetching fresh NOAA OISST v2.1 grids from NOAA CoastWatch ERDDAP and NASA GISS `calculated_d18O_v1_1.nc`:

- **`pytest -v`:** **8/8 PASSED** in `17.58s` (7/8 passed, 1 skipped prior to downloading raw OISST grids).
- **NOAA OISST v2.1 & NASA GISS independent spot checks (exact match to `results/assumptions_audit.json`):**
  - Réunion Island (`-21.1°S, 55.5°E`) on Day 508 (`2015-07-29`): `SST = 23.999°C` (`anom = +0.441°C`).
  - 7th-Arc Day 0 (`2014-03-08`) OISST & GISS $\delta^{18}\text{O}_{sw}$:
    - `26.0°S, 101.21°E`: `SST = 22.93°C`, `d18O_sw = +0.5171‰`
    - `30.0°S,  97.98°E`: `SST = 21.62°C`, `d18O_sw = +0.5457‰`
    - `34.5°S,  93.00°E`: `SST = 18.74°C`, `d18O_sw = +0.4866‰`
    - `38.0°S,  87.45°E`: `SST = 15.82°C`, `d18O_sw = +0.4406‰`
    - `40.0°S,  83.00°E`: `SST = 15.32°C`, `d18O_sw = +0.3712‰`
  - SIO basin GISS $\delta^{18}\text{O}_{sw}$ range: `[-0.337‰, +0.551‰]`, mean `+0.380‰`, std `0.177‰`.
- **Fresh-clone bit-for-bit reproduction (with GISS manually fetched):** Regenerating `ensemble_lagrangian.npz` (`6,200` paths) and `corridors_nonparam.npz` (`12,400` paths) and running `src.assumptions_audit` and `src.unblind_targets` yielded **zero diff (`diff -u`)** against committed `results/assumptions_audit.json` and `results/unblinded_posteriors.json` (`Extended`: `-30.94° ± 2.69°`, `P(<36°S) = 0.53%`; `A2-G1`: `-30.84° ± 3.92°`).
- **Independent-seed control check (`seed=424242` / `535353`, `N=160` per class, Model C):**
  - Full-drift: `MAE = 1.45°`, `Cov90 = 0.944` (vs committed `1.38°`, `0.948`).
  - Wrong-Ocean (North Atlantic): `AUROC = 0.9983`, `Rej@5% = 0.994` (vs committed `0.9987`, `0.994`).
  - Scrambled-Season: `AUROC = 0.9990`, `Rej@5% = 0.994` (vs committed `0.9989`, `0.994`).

---

## 3. Required Revisions (Blocking `ACCEPT`)

### R1. Silent NASA GISS Fallback Breaks Fresh-Clone Reproducibility (`src/fetch_oisst.py:157-159`, `src/physics.py:174-178, 217-218`)
- **Defect:** `.gitignore:1-2` excludes `data/raw/*.nc` and `data/raw/*.npz`, and `src/fetch_oisst.py:157-159` only parses `giss_calculated_d18O_v1_1.nc` if it already exists on disk — it never downloads it. In a clean `git clone`, running `python3 -m src.fetch_oisst` leaves `giss_d18o_sio.npz` absent. `OceanGrid.load` (`src/physics.py:174-178`) then silently sets `d18o_sw = None`, and `OceanGrid.sample_d18o_sw` (`src/physics.py:217-218`) **silently substitutes a constant `0.35‰`**.
- **Measured Impact (M4):** On the unblinded `Extended_ATSB_DeDeckker_24_18_25` target, silent GISS fallback shifts Model C's posterior mean by **`-1.04°` southward** (`-30.940° ± 2.689°`, `P(<36°S) = 0.53%` with GISS vs **`-31.977° ± 2.593°`**, `P(<36°S) = 1.04%` without GISS) with zero error or warning.
- **Required Fix:**
  1. Download `https://data.giss.nasa.gov/o18data/calculated_d18O_v1_1.nc` automatically in `src/fetch_oisst.py` if missing.
  2. Raise `FileNotFoundError` in `OceanGrid.load` if `giss_npz` is explicitly passed and does not exist (keep `giss_npz=None` for the North Atlantic grid), rather than silently falling back to `0.35‰`.
  3. Add a permanent pytest regression test in `tests/test_barnacle_pipeline.py` verifying missing `giss_npz` raises `FileNotFoundError`, and declare `[project] dependencies = ["numpy", "scipy", "pytest"]` in `pyproject.toml`.

### R2. Partial Inverse Crime in `src/controls.py:67-74` — Quantify & Disclose Out-of-Model Drift Coverage Drop
- **Defect:** `generate_planted_injections` (`src/controls.py:67-74`) generates test trajectories using the **exact same** `simulate_lagrangian_ensemble` drift physics (`_sio_gyre_velocity_deg_per_day` + Doob bridge) as Models A/C, differing only in seed and mild eddy/windage jitter (`0.032` vs `0.028`; `0.008` vs `0.006`).
- **Adversarial Stress Test (M4):** When we planted `N = 160` full-drift shells along **drift-velocity-free Fourier corridors** (Model B's path family, completely independent of the gyre velocity field) with identical GISS $\delta^{18}\text{O}_{sw}$, $Q_{10} \sim U(1.2, 2.0)$, and noise, Model C's calibration degraded:
  - **MAE:** `1.38°` → **`2.52°`**
  - **90% CI empirical coverage:** `94.8%` → **`66.2%`** (below the Gate 1 `80%` floor)
  - **Median `log_evidence`:** `+2.94` → `+0.94` (still well above the `-2.93` null-rejection threshold).
- **Required Fix:** Disclose this exact out-of-model drift stress test (`MAE = 2.52°`, `Cov90 = 66.2%`) in `GRIEF.md` (Critique 2) and `STATUS.md` (and/or add it to `src/controls.py` as an auxiliary robustness diagnostic) so the `±2.69°` posterior uncertainty is transparently framed as conditional on the parameterized gyre drift ensemble.

### R3. In-Sample Trajectory Leakage in `src/assumptions_audit.py:78-80, 121-123`
- **Defect:** Both the Assumption 2 attachment-delay sweep (`src/assumptions_audit.py:78-80`) and the Assumption 4 sub-surface shift check (`src/assumptions_audit.py:121-123`) draw synthetic test shells from `ens["sst"][k, m]` — the **exact same ensemble** passed into `mc = HierarchicalIsotopeModel(ens)`. This produces an optimistic MAE (`delay=354d` MAE `2.922°` vs held-out `3.231°` in `controls.py`).
- **Required Fix:** Generate held-out trajectories with an independent seed in `src/assumptions_audit.py` (matching `src/controls.py`), rerun `src.assumptions_audit`, and update `ASSUMPTIONS.md` with the held-out numbers.

---

## 4. Minor / Advisory Notes (Non-Blocking, Disclose or Clean Up)

1. **Synthetic target $\delta^{18}\text{O}_w$ conversion (`src/unblind_targets.py:39, 71`):** Converting published temperature summaries (`27→24.5°C` and Mg/Ca `24→18→25°C`) into $\delta^{18}\text{O}_c$ assuming constant `d18o_w = 0.45‰` before inverting with Model C's spatially varying GISS `d18o_sw` (`+0.37‰` to `+0.55‰`) introduces a small (`~0.3–0.4°C`) artificial mismatch (largely absorbed by `sigma_eta = 0.215‰`). Mention this explicitly alongside `GRIEF.md` Critiques 1 & 3.
2. **Joint posterior trajectory independence (`src/unblind_targets.py:131`):** `ll_joint = res_a2g1[k].log_lik + res_ext[k].log_lik` assumes conditional independence of the two barnacles' drift trajectories and systematic offsets given $\phi_0$, even though both rode the same flaperon. Numerical effect is minor (`-30.94°` → `-30.57°`) because A2-G1 is nearly flat, but should be noted as an approximation.
3. **Wrong-ocean null difficulty (`src/controls.py:168-206`):** North Atlantic trajectories are 6 months out of seasonal phase (Northern vs Southern Hemisphere) and `+0.40‰` saltier (`0.85‰` vs `0.45‰`), making `AUROC = 0.999` a strong sanity check rather than a hard Southern-Hemisphere basin discrimination test (e.g., South Atlantic/South Pacific).
4. **Dead code & quantization (`src/models.py:419, 426`):** `vb = np.exp(...)` at `src/models.py:426` is unused; `t_att` is quantized to multiples of 10 days in `_get_pred_grid` (`src/models.py:419`), which is benign relative to `age_sigma_days = 25` but worth removing dead code.
