# Implicit Assumptions Audit (`ASSUMPTIONS.md`)

Every implicit physical, geochemical, and statistical assumption in our barnacle $\delta^{18}\text{O}$–SST Bayesian inversion is listed below, along with an executable mathematical/numerical proof or concrete counterexample computed from fresh public NOAA OISST v2.1 (2014-03-08 to 2015-07-29) and NASA GISS LeGrande & Schmidt (2006) grids (`src/assumptions_audit.py` → `results/assumptions_audit.json`).

---

## Assumption 1: Seawater $\delta^{18}\text{O}_{sw}$ is constant across the Southern Indian Ocean (SIO)
- **Status:** **DISPROVED (Concrete Counterexample)**
- **Evidence (NASA GISS LeGrande & Schmidt 2006, 1°×1° surface layer):**
  - Across the SIO basin (`45°S–10°S`, `45°E–115°E`), observed/gridded surface $\delta^{18}\text{O}_{sw}$ spans **`-0.337‰` to `+0.551‰`** (total span **`0.888‰`**), equivalent to a **`3.882°C` apparent SST error** ($4.37 \times 0.888$) if treated as constant!
  - Along the MH370 7th Arc itself, $\delta^{18}\text{O}_{sw}$ varies non-monotonically with the subtropical salinity maximum:
    - `26.0°S`: `+0.5171‰`
    - `30.0°S`: `+0.5457‰` (subtropical evaporation/salinity maximum)
    - `34.5°S`: `+0.4866‰`
    - `38.0°S`: `+0.4406‰`
    - `40.0°S`: `+0.3712‰` (fresher Subantarctic Front water)
    - Réunion Island (`21.1°S, 55.5°E`): `+0.4405‰`
  - **Concrete counterexample:** Comparing `40.0°S` (`+0.3712‰`) to `26.0°S` (`+0.5171‰`) gives $\Delta\delta^{18}\text{O}_{sw} = +0.1459‰$, or **`+0.637°C` apparent SST bias** (and `40.0°S` to Réunion gives `+0.303°C`). Moreover, if a trajectory dips south of 40°S into fresher Subantarctic water (`-0.337‰`), naive constant-$\delta^{18}\text{O}_{sw}$ inversion underestimates SST by up to `3.4°C`!
- **Mitigation:** Model C explicitly samples the 2D NASA GISS $\delta^{18}\text{O}_{sw}(\phi(t), \lambda(t))$ field along every trajectory AND marginalizes over a basin-scale salinity/evaporation perturbation $\epsilon_w \sim \mathcal{N}(0, 0.15^2)\,\text{‰}$.

---

## Assumption 2: Barnacle attachment delay ($\tau_{\text{delay}} = t_{\text{attach}} - t_{\text{crash}}$) preserves 7th-arc crash-latitude discriminability
- **Status:** **PROVED FOR $\tau_{\text{delay}} \le 120$ DAYS; DISPROVED (COLLAPSES) FOR $\tau_{\text{delay}} \ge 300$ DAYS (A2-G1 REGIME)**
- **Evidence (Model C delay sweep on independent held-out trajectories over 2014–2015 NOAA OISST v2.1 across 26°S, 30°S, 34.5°S, 38°S; `seed = 20140308 + 77777`, `eddy_sigma_deg = 0.032`, `windage_scale = 0.008`):**
  | Attachment Delay $\tau_{\text{delay}}$ | Shell Age | Model C MAE (°lat) | Mean Posterior SD (°lat) |
  |---:|---:|---:|---:|
  | `0 d` | `508 d` | **`1.014°`** | `1.591°` |
  | `30 d` | `478 d` | **`1.292°`** | `1.780°` |
  | `60 d` | `448 d` | **`1.388°`** | `2.065°` |
  | `120 d` | `388 d` | **`1.722°`** | `2.274°` |
  | `200 d` | `308 d` | `2.056°` | `2.572°` |
  | `300 d` | `208 d` | `2.592°` | `3.264°` |
  | **`354 d` (A2-G1)** | **`154 d`** | **`3.413°`** | **`3.860°`** |
- **Mathematical/Physical Proof:** Because trajectories from all 7th-arc latitudes (`25°S–40°S`) converge into the South Equatorial Current / Madagascar–Réunion approach corridor during the final ~5 months before beaching (Feb–Jul 2015), a 154-day late-colonizing shell (like Al-Qattan et al. 2023 specimen A2-G1, $\tau_{\text{delay}} = 354$ days) loses most early-drift meridional separation: posterior SD widens from `1.59°` (at $\tau=0$) to **`3.86°`** (nearly flat across the `15°` prior band whose uniform SD is `15/√12 = 4.33°`). Full-drift controls confirm this (`N=1,000` short-154d MAE = `3.23°`, SD = `3.86°`, 90% CI coverage = `93.6%`).

---

## Assumption 3: Linear shell-distance-to-time mapping ($Q_{10} = 1.0$) is an adequate proxy for *Lepas anatifera* growth
- **Status:** **DISPROVED (Concrete Counterexample)**
- **Evidence (38°S → Réunion mean 2014–2015 OISST trajectory, von Bertalanffy growth `r0=0.11 mm/d, L_max=42 mm`):**
  - Comparing temperature-insensitive growth ($Q_{10} = 1.0$) against realistic poikilotherm thermal sensitivity ($Q_{10} = 2.0$) along a 38°S → Réunion trajectory (cold early water ~15°C → warm late water ~25°C):
    - **Maximum calendar timing lag:** **`63.26 days`** (over 2 months of phase error!)
    - **Mean calendar timing lag:** **`35.05 days`**
    - **Maximum SST mismatch at identical shell fraction $u$:** **`5.222°C`**
    - **RMSE SST mismatch across shell:** **`1.885°C`**
  - This directly explains why Model A (linear time mapping) suffered degraded full-drift MAE (`1.66°` vs Model C's `1.38°`) and failed Gate 3 (`WrongOcean Rej = 57.6%` vs Model C's `99.4%`).
- **Mitigation:** Model C explicitly integrates the coupled temperature-dependent von Bertalanffy ODE over $Q_{10} \in \{1.0, 1.4, 1.8, 2.2\}$.

---

## Assumption 4: Satellite skin SST (NOAA OISST v2.1) equals *Lepas* habitat temperature at 0.5–2 m flaperon keel depth
- **Status:** **PARTIALLY SENSITIVE (Bounded Numerical Sensitivity Proof)**
- **Evidence (2014-03-08 Day-0 NOAA OISST v2.1 along the 7th Arc, 25°S–40°S):**
  - Day-0 SST drops from **`23.90°C` at 25.0°S** to **`15.32°C` at 40.0°S**, a meridional gradient of **`+0.621°C / °lat`**.
  - A systematic `-0.5°C` unmodeled sub-surface cooling (cool-skin / diurnal-warming or shallow mixed-layer bias) evaluated on independent held-out trajectories at `34.5°S` shifts the posterior mean southward by **`-0.653°`** in Model A and **`-0.634°`** in Model C (bounded by $\Delta\phi \approx \delta T / (\partial T/\partial\phi) \approx -0.8^\circ$ per $-0.5^\circ\text{C}$).
- **Mitigation:** Model C applies an explicit sub-surface prior $\delta T_{\text{sub}} \sim \mathcal{N}(-0.20, 0.30^2)\,^\circ\text{C}$ integrated analytically into the correlated shell-level covariance $\Sigma$.

---

## Assumption 5: 1971–2000 SST climatology can substitute for actual 2014–2015 daily NOAA OISST v2.1 anomalies
- **Status:** **DISPROVED (Concrete Counterexample — Significant Warm Anomaly in 2014–2015 SIO)**
- **Evidence (NOAA OISST v2.1 `anom` sampled along all 6,200 SIO trajectories, 2014-03-08 to 2015-07-29):**
  - Mean 2014–2015 SIO SST anomaly: **`+0.589°C`** (substantially warmer than 1971–2000 climatology!)
  - Standard deviation: **`0.703°C`**
  - 5th–95th percentile range: **`[-0.598°C, +1.732°C]`**
  - Maximum absolute anomaly encountered: **`3.760°C`**
  - Using 1971–2000 climatology alone would bias inverted crash latitudes **~1.0° northward** (since the actual 2014–2015 SIO was `+0.59°C` warmer than climatology). All primary models therefore use actual daily 2014–2015 NOAA OISST v2.1 (`clim + anom`), and we report the climatology-only shift explicitly in unblinded sensitivity checks.

---

## Assumption 6: Quadratic Killingley & Newman (1982) BBPE vs. Linearized Al-Qattan et al. (2023) Calibration
- **Status:** **PROVED NEGLIGIBLE (< 0.26°C) FOR CURVATURE; INTERCEPT UNCERTAINTY MUST BE MARGINALIZED**
- **Evidence:** Over the entire SIO range `14°C–28°C`, the quadratic curvature term `+0.07 (d18O_c - d18O_w)^2` differs from the linearized form by at most **`0.259°C`** (`-0.065°C` at 18°C, `-0.029°C` at 25°C). By contrast, species-specific vital-effect intercept uncertainty ($\pm 0.5\text{–}1.0^\circ\text{C}$) is the dominant calibration risk and is explicitly marginalized in Model C ($\sigma_{\text{cal}} = 0.60^\circ\text{C}$) plus swept across `[-1.0°C, +1.0°C]` in sensitivity analysis.

---

## Assumption 7: Conditional Independence of Intra-Shell Isotope Measurements (Pre-Unblinding Control Bug Discovery)
- **Status:** **DISPROVED BY BLIND CONTROLS (Caught & Fixed Pre-Unblinding)**
- **Evidence:** In our first blind 4,000-trial control run, treating $N = 28$ intra-shell isotope points as conditionally independent ($\Sigma = \sigma^2 I_{28}$) produced severe posterior overconfidence (**90% CI coverage = `33.5%` in Model A, `39.1%` in Model C**). Replacing the diagonal covariance with an exact mesoscale AR(1) + correlated-offset Cholesky covariance ($\tau_{\text{corr}} = 55$ days) restored proper calibration (**Model C 90% CI coverage = `94.8%` on full-drift and `93.6%` on short-154d**, verified against `scipy.stats.multivariate_normal.logpdf` to `< 1e-10` in `tests/test_barnacle_pipeline.py`).
