# MH370 Barnacle Oxygen-Isotope & NOAA OISST v2.1 Bayesian Inversion (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25163586.svg)](https://doi.org/10.5281/zenodo.25163586)

> **Policy Notice:** This archival open-science repository is under a **social embargo** (no X/social media promotion or external outreach). See [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md).

A blind, pre-registered, three-model Bayesian inversion of goose-barnacle (*Lepas*) shell calcite oxygen-isotope ($\delta^{18}\text{O}$) thermal profiles recovered from the Malaysia Airlines Flight 370 (MH370) Réunion flaperon, evaluated directly against **daily `0.25°` NOAA OISST v2.1 (2014–2015)** and **gridded NASA GISS seawater $\delta^{18}\text{O}_{sw}$** across the South Indian Ocean.

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1 + R2) performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Audit:** R2 **`VERDICT: ACCEPT`** (all three blocking R1 CLEAN_ROOM referee items and four non-blocking notes resolved, `9/9` pytest tests passed on full data, fresh-clone diff bit-for-bit identical — see [`REFEREE_R1.md`](REFEREE_R1.md) and [`REFEREE_R2.md`](REFEREE_R2.md)).

---

## Headline Scientific Findings

1. **Hierarchical Isotope Model (Model C) Wins 4,000-Trial Pre-Unblinding Control Suite:**
   Tested blindly across `4,000` synthetic controls (`1,000` full-drift planted shells, `1,000` short 154-day A2-G1-like shells, and `2,000` wrong-ocean and scrambled-season nulls), **Model C (`HierarchicalIsotopeModel`)** is the sole model passing all three pre-registered gates (`G1`, `G2`, `G3`):
   - Full-drift planted injections (`26°S–38°S`): **`MAE = 1.38°`**, **`90% CI coverage = 94.8%`**, `SD = 1.89°`, `Pair(26/34.5) = 96.0%`, `Pair(30/38) = 100.0%`.
   - Short-154d A2-G1-like injections: `MAE = 3.23°`, `90% CI coverage = 93.6%`, `SD = 3.86°`.
   - Null rejection (`N = 2,000`): **`99.4%`** wrong-ocean (North Atlantic) rejection (**`AUROC = 0.999`**) and **`99.4%`** scrambled-season rejection (**`AUROC = 0.999`**).
2. **Short 154-Day A2-G1 Shell Alone Cannot Discriminate Crash Latitude Across `25°S–38°S`:**
   Because the published Al-Qattan et al. (2023) A2-G1 shell spans only the final ~154 days before landfall (implying a ~354-day attachment delay after 8 March 2014), Model C returns **`30.84°S ± 3.92°`** (MAP `27.0°S`, 90% CI **`[25.6°, 38.3°]`**, `P(>30°S) = 44.4%`, `P(30–36°S) = 44.5%`, `P(<36°S) = 11.1%`).
3. **Extended Larger-Shell Sequence Favors `30°S–36°S` and Strongly Disfavors South of `36°S` (Conditional on Drift Model):**
   For the ATSB Appendix F / De Deckker larger-shell temperature sequence (`24 → 18 → 25°C`), Model C yields **`30.94°S ± 2.69°`** (MAP `30.5°S`, 90% CI **`[26.4°, 35.3°]`**), with **`P(30–36°S) = 66.6%`**, `P(>30°S) = 32.8%`, and **`P(<36°S) = 0.53%`** (if `T_min = 16.5°C`, `P(30–36°S) = 89.0%–91.3%`, `P(<36°S) = 3.0%`). Combining A2-G1 and the extended shell gives `30.57°S ± 2.61°`, 90% CI `[26.3°, 34.9°]`, `P(30–36°S) = 62.5%`, `P(<36°S) = 0.26%`.
4. **Explicit Out-of-Model Drift Uncertainty Disclosure:**
   When tested on `N = 160` drift-velocity-free Fourier corridors outside the parameterized gyre drift ensemble, Model C degrades from **`MAE 1.38° → 2.52°`** and **`Cov90 94.8% → 66.2%`** (median `log_evidence +2.94 → +0.94`). The reported `±2.69°` posterior uncertainty is therefore explicitly conditional on the parameterized South Indian Ocean gyre drift ensemble (see [`GRIEF.md`](GRIEF.md) Critique 2).

---

## Summary Tables

### Pre-Unblinding 4,000-Trial Control Benchmark (`results/controls_summary.json`)

| Model | Full-Drift MAE / Cov90 | Short-154d MAE / Cov90 | Wrong-Ocean Rej (AUROC) | Scrambled Rej (AUROC) | Gates (G1 / G2 / G3) |
|---|---|---|---|---|---|
| **Model C (`HierarchicalIsotopeModel`, Winner)** | **`1.38°` / `94.8%`** | **`3.23°` / `93.6%`** | **`99.4%` (`0.999`)** | **`99.4%` (`0.999`)** | **PASS / PASS / PASS** |
| Model A (`ForwardLagrangianModel`) | `1.66°` / `80.3%` | `3.39°` / `83.2%` | `57.6%` (`0.891`) | `84.4%` (`0.968`) | PASS / PASS / FAIL |
| Model B (`ThermalEnvelopeModel`) | `2.11°` / `99.9%` | `3.46°` / `99.9%` | `23.1%` (`0.739`) | `24.6%` (`0.674`) | FAIL / PASS / FAIL |

### Unblinded Réunion Flaperon Barnacle Posteriors (`results/unblinded_posteriors.json`, Model C)

| Record | Posterior Mean ± SD | MAP | 90% CI | `P(>30°S)` | `P(30–36°S)` | `P(<36°S)` |
|---|---|---|---|---:|---:|---:|
| **A2-G1 (154d, `27→24.5°C`)** | **`30.84°S ± 3.92°`** | `27.0°S` | `[25.6°, 38.3°]` | `44.4%` | `44.5%` | `11.1%` |
| **Extended Larger Shell (`24→18→25°C`)** | **`30.94°S ± 2.69°`** | `30.5°S` | `[26.4°, 35.3°]` | `32.8%` | **`66.6%`** | **`0.53%`** |
| **Joint (A2-G1 + Extended)** | `30.57°S ± 2.61°` | `30.5°S` | `[26.3°, 34.9°]` | `37.2%` | `62.5%` | `0.26%` |

---

## Key Caveats & Limitations

See [`ASSUMPTIONS.md`](ASSUMPTIONS.md) for six explicit assumption audits (using an independent held-out trajectory seed `20140308 + 77777` for Assumptions 2 & 4) and [`GRIEF.md`](GRIEF.md) for the full adversarial self-critique:
- **Drift model conditioning:** Out-of-model Fourier-corridor trajectories inflate Model C MAE from `1.38° → 2.52°` and reduce 90% CI coverage from `94.8% → 66.2%`.
- **Attachment delay:** A 354-day delay (as in A2-G1) washes out crash-latitude information (`MAE = 3.413°`, `SD = 3.860°` on held-out shells).
- **Subsurface SST offset:** A `-0.5°C` systematic thermal offset shifts inferred latitude by `-0.634°` (Model C) / `-0.653°` (Model A).

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                  # 6 explicit assumption audits with held-out counterexamples
├── CITATION.cff                    # Machine-readable citation metadata
├── FREEZE.md                       # Immutable pre-registration (untouched since commit 9815170)
├── GRIEF.md                        # Adversarial referee self-critique & R1->R2 disclosures
├── LAUNCH_FACTS.md                 # Verified R2 headline receipt & social embargo notice
├── LICENSE                         # CC-BY-4.0 license
├── REFEREE_R1.md                   # Blind CLEAN_ROOM R1 audit (MINOR REVISION)
├── REFEREE_R2.md                   # Blind CLEAN_ROOM R2 audit (VERDICT: ACCEPT)
├── STATUS.md                       # Chronological lane checklist & verification log
├── pyproject.toml                  # Python dependencies & pytest configuration
├── results/
│   ├── assumptions_audit.json
│   ├── controls_summary.json
│   └── unblinded_posteriors.json
├── src/
│   ├── __init__.py
│   ├── assumptions_audit.py        # Independent held-out sensitivity & assumption tests
│   ├── controls.py                 # 4,000-trial pre-unblinding benchmark & out-of-model stress test
│   ├── fetch_oisst.py              # Auto-fetcher for NOAA OISST v2.1 daily & NASA GISS d18O_sw
│   ├── models.py                   # Models A, B, and C (AR(1) + correlated-offset Cholesky)
│   ├── physics.py                  # 7th-arc geometry, Killingley & Newman (1982), Q10 growth, OceanGrid
│   └── unblind_targets.py          # Unblinded inversion of A2-G1, Extended, and Joint records
└── tests/
    └── test_barnacle_pipeline.py   # 9 permanent pytest regression tests
```

---

## Reproducing From Scratch

Requires Python `>= 3.10`, `numpy`, `scipy`, and `pytest` (declared in `pyproject.toml`).

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pytest

# 1. Run permanent unit & regression tests (8 standalone tests pass without data; 9/9 pass after fetch)
python -m pytest -v

# 2. Auto-fetch public NOAA OISST v2.1 (2014-2015) and NASA GISS d18O_sw (~35 MB total)
python -m src.fetch_oisst

# 3. Reproduce full 4,000-trial controls, assumptions audit, and unblinded posteriors
python -m src.controls
python -m src.assumptions_audit
python -m src.unblind_targets
```

---

## Primary Data Sources & Credit

- NOAA National Centers for Environmental Information (NCEI) Optimum Interpolation Sea Surface Temperature (OISST) v2.1 daily `0.25°` gridded dataset (2014–2015).
- NASA Goddard Institute for Space Studies (GISS) Global Seawater Oxygen-18 Database (`calculated_d18O_v1_1.nc`, LeGrande & Schmidt 2006).
- Published MH370 Réunion flaperon *Lepas* barnacle $\delta^{18}\text{O}$ records: Al-Qattan et al. (2023, *AGU Advances*) and ATSB Appendix F / De Deckker (2016).

---

## License

Released under [CC-BY-4.0](LICENSE).

---

## Citation

```bibtex
@software{pinho_2026_mh370_barnacle_oisst,
  author       = {Pinho, Ricardo},
  title        = {{Blind Clean-Room Bayesian Inversion of MH370 Réunion Flaperon Barnacle Oxygen-Isotope Profiles Using Daily NOAA OISST v2.1 and NASA GISS Seawater d18O}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25163586},
  url          = {https://doi.org/10.5281/zenodo.25163586}
}
```
