# LAUNCH_FACTS.md — MH370 Barnacle Oxygen-Isotope & NOAA OISST v2.1 Bayesian Inversion (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-barnacle-oisst-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25163586 (Concept DOI: `10.5281/zenodo.25163585`; Record: https://zenodo.org/records/25163586)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1 + R2) performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R2 `VERDICT: ACCEPT` (all 3 blocking R1 CLEAN_ROOM referee items + 4 non-blocking notes resolved, `9/9` pytest passed on full data, fresh-clone diff identical — see `REFEREE_R1.md` and `REFEREE_R2.md`).
- **License:** CC-BY-4.0 (`LICENSE`).

## Verified R2 Headline Numbers (Bit-for-Bit Reproduced)

### 1. Primary Data Sources
- **Sea Surface Temperature:** NOAA OISST v2.1 daily `0.25°` gridded SST (`2014-03-08` to `2015-07-29`, 509 days) for South Indian Ocean (SIO) and North Atlantic (NATL) null control.
- **Seawater $\delta^{18}\text{O}_{sw}$:** NASA GISS Global Seawater Oxygen-18 Database (`giss_calculated_d18O_v1_1.nc`, auto-fetched by `src/fetch_oisst.py`, strict load with `FileNotFoundError` if missing).

### 2. Pre-Unblinding 4,000-Trial Control Benchmark (`results/controls_summary.json`)
- **Winner — Model C (`HierarchicalIsotopeModel`, G1=PASS, G2=PASS, G3=PASS):**
  - **Full-drift planted injections ($N = 1{,}000$ across 26°S, 30°S, 34.5°S, 38°S):** `MAE = 1.38°`, `90% CI coverage = 94.8%`, `SD = 1.89°`, `Pair(26/34.5) = 96.0%`, `Pair(30/38) = 100.0%`.
  - **Short-154d A2-G1-like injections ($N = 1{,}000$):** `MAE = 3.23°`, `90% CI coverage = 93.6%`, `SD = 3.86°` (honest uncertainty widening).
  - **Null controls ($N = 2{,}000$):** Wrong-Ocean (North Atlantic) rejection = **`99.4%`** (**`AUROC = 0.999`**); Scrambled-Season rejection = **`99.4%`** (**`AUROC = 0.999`**).
- **Out-of-Model Drift Stress Test (R2 disclosure, $N = 160$ Fourier corridors):**
  - Model C degrades from **`MAE 1.38° → 2.52°`**, **`Cov90 94.8% → 66.2%`**, and median `log_evidence +2.94 → +0.94`. Reported `±2.69°` posterior uncertainty is conditional on the parameterized gyre drift ensemble (`GRIEF.md` Critique 2).
- **Competing Models (eliminated pre-unblinding):**
  - **Model A (`ForwardLagrangianModel`, G1=PASS, G2=PASS, G3=FAIL):** Full-drift `MAE = 1.66°`, `Cov90 = 80.3%`, Wrong-Ocean rejection `57.6%` (`AUROC = 0.891`), Scrambled rejection `84.4%` (`AUROC = 0.968`).
  - **Model B (`ThermalEnvelopeModel`, G1=FAIL, G2=PASS, G3=FAIL):** Full-drift `MAE = 2.11°`, `Cov90 = 99.9%`, Wrong-Ocean rejection `23.1%` (`AUROC = 0.739`), Scrambled rejection `24.6%` (`AUROC = 0.674`).

### 3. Unblinded Réunion Flaperon Barnacle Posteriors (`results/unblinded_posteriors.json`, Model C)
- **A2-G1 154-day shell alone (Al-Qattan et al. 2023, `27→24.5°C`):**
  - Mean **`30.84°S ± 3.92°`**, MAP `27.0°S`, 90% CI **`[25.6°, 38.3°]`** (`[-38.26°, -25.57°]`).
  - `P(>30°S) = 44.4%`, `P(30–36°S) = 44.5%`, `P(<36°S) = 11.1%` (non-discriminative across 25–38°S due to 354 d attachment delay).
- **Extended larger-shell sequence (ATSB Appendix F / De Deckker, `24→18→25°C`):**
  - Mean **`30.94°S ± 2.69°`**, MAP `30.5°S`, 90% CI **`[26.4°, 35.3°]`** (`[-35.33°, -26.43°]`).
  - **`P(30–36°S) = 66.6%`**, `P(>30°S) = 32.8%`, **`P(<36°S) = 0.53%`** (conditional on parameterized gyre drift; if `T_min = 16.5°C`, `P(30–36°S) = 89.0%–91.3%`, `P(<36°S) = 3.0%`).
- **Joint (A2-G1 + Extended):**
  - Mean **`30.57°S ± 2.61°`**, MAP `30.5°S`, 90% CI **`[26.3°, 34.9°]`** (`[-34.92°, -26.30°]`).
  - `P(30–36°S) = 62.5%`, `P(>30°S) = 37.2%`, `P(<36°S) = 0.26%`.
