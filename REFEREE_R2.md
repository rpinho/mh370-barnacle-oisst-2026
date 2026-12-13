# Blind CLEAN_ROOM Referee Report — Round 2 (`REFEREE_R2.md`)

**Target Repository:** `rpinho/mh370-barnacle-oisst-2026 (pre-release commit e4c6c933)`
**Audited Commit:** `e4c6c933` (`HEAD`)
**Audit Date (UTC):** 2026-12-13
**Protocol:** `SWARM_IT_RULES.md` (strict blind CLEAN_ROOM verification; MH370 social embargo respected — GitHub + Zenodo only, NO X/social)

---

## VERDICT: ACCEPT

All three blocking R1 revisions (`R1`–`R3`) and all four non-blocking advisory items have been resolved cleanly, with `FREEZE.md` untouched since commit `9815170` (`git diff 9815170..HEAD -- FREEZE.md` empty) and full zero-manual-step clean-clone bit-for-bit reproducibility independently verified on M4.

---

## R2 Verification Checklist

1. **R1 (Silent GISS Fallback & Packaging) — VERIFIED PASS:**
   - `src/fetch_oisst.py:131-146, 195-197` automatically downloads NASA GISS `calculated_d18O_v1_1.nc` via atomic temp-file replace and parses `giss_d18o_sio.npz`.
   - `src/physics.py:174-180` raises `FileNotFoundError` when an explicit `giss_npz` path is missing while preserving `giss_npz=None` for the North Atlantic control grid.
   - `tests/test_barnacle_pipeline.py:193-210` adds permanent regression test `test_ocean_grid_missing_giss_raises_file_not_found`.
   - `pyproject.toml:1-5` declares `dependencies = ["numpy", "scipy", "pytest"]`.
2. **R2 (Out-of-Model Drift Stress Disclosure) — VERIFIED PASS:**
   - `GRIEF.md` (Critique 2) and `STATUS.md` explicitly disclose the out-of-model Fourier-corridor stress test (`MAE 1.38° → 2.52°`, `Cov90 94.8% → 66.2%`, median `log_evidence +2.94 → +0.94`) and frame the `±2.69°` posterior uncertainty as conditional on the parameterized gyre drift ensemble.
3. **R3 (Held-Out Seed in `src/assumptions_audit.py`) — VERIFIED PASS:**
   - `src/assumptions_audit.py:67-134` now draws test shells from an independent held-out ensemble (`seed = 20140308 + 77777`, `eddy_sigma_deg = 0.032`, `windage_scale = 0.008`) for both Assumptions 2 and 4.
   - `ASSUMPTIONS.md` and `results/assumptions_audit.json` updated consistently (`delay=354d` MAE `3.413°`, SD `3.860°`; `-0.5°C` shift `-0.653°` Model A / `-0.634°` Model C).
4. **Non-Blocking Cleanups — VERIFIED PASS:**
   - Dead `vb` variable removed from `src/models.py`.
   - Synthetic `d18o_w = 0.45‰` conversion mismatch, joint trajectory independence approximation, and hemispheric/salinity wrong-ocean null difficulty disclosed in `GRIEF.md`.
5. **Independent Clean Fresh-Clone Reproduction on M4 — VERIFIED BIT-FOR-BIT PASS:**
   - `git clone` of commit `e4c6c933` → `uv run python3 -m src.fetch_oisst` (zero manual downloads; auto-fetched NASA GISS + NOAA OISST v2.1 SIO & NATL) → **`uv run pytest -v`: 9/9 PASSED** (`55.55s`) → regenerated 6,200 Lagrangian + 12,400 corridor paths → ran `src.assumptions_audit` & `src.unblind_targets` → **`diff -u` ZERO DIFF** on both `results/assumptions_audit.json` and `results/unblinded_posteriors.json`.

---

## Release Gate Note
- Cleared for **private/archival GitHub + Zenodo DOI release** (subject to `egress-gate scan`).
- **MH370 SOCIAL EMBARGO REMAINS IN FORCE:** No X/social posts, Reels, or external outreach.
