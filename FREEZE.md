# Pre-Registration & Protocol Freeze (FREEZE.md)

**Project:** Independent Multi-Model Bayesian Inversion of Réunion Flaperon Pelagic Barnacle (*Lepas anatifera*) $\delta^{18}\text{O}$ SST & Shell-Growth Records Against Fresh Public NOAA OISST v2.1 Daily Grids
**Date Frozen (UTC):** 2026-12-13T16:43:00Z
**Blinding Status:** BLIND — No real flaperon barnacle data has been scored. All models, grids, synthetic injections, and null controls are frozen below prior to unblinding.

---

## 1. Public Raw Data Inputs (Exact Specifications)

1. **NOAA OISST v2.1 Daily SST & Anomaly (`ncdcOisst21Agg_LonPM180`, NOAA NCEI / CoastWatch ERDDAP)**
   - **Time window:** `2014-03-08T12:00:00Z` (Day 0, MH370 crash) through `2015-07-29T12:00:00Z` (Day 508, Réunion flaperon recovery), $N_t = 509$ daily slices.
   - **Target basin (Southern Indian Ocean, SIO):** `lat ∈ [-45.0°, -10.0°]` (stride 2 → 0.5° grid, 71 points), `lon ∈ [45.0°, 115.0°]` (stride 2 → 0.5° grid, 141 points). Variables: `sst` (°C) and `anom` (°C, relative to 1971–2000 climatology; climatology recovered via `clim = sst - anom`).
   - **Wrong-ocean control basin (North Atlantic, NATL):** `lat ∈ [10.0°, 45.0°]` (0.5° grid, 71 points), `lon ∈ [-75.0°, -5.0°]` (0.5° grid, 141 points), same 509 daily slices (`2014-03-08` to `2015-07-29`).

2. **NASA GISS Global Seawater Oxygen-18 Database (LeGrande & Schmidt, 2006, *GRL* 33, L12604)**
   - Source: `https://data.giss.nasa.gov/o18data/calculated_d18O_v1_1.nc` (1°×1° global surface $\delta^{18}\text{O}_{sw}$, VSMOW ‰) and `o18wobs.txt`.
   - Used to extract the exact spatial $\delta^{18}\text{O}_{sw}(\phi, \lambda)$ field across the SIO (`45°S–10°S`, `45°E–115°E`) for Model C and `ASSUMPTIONS.md`.

3. **7th Arc Coordinate Parameterization**
   - Great-circle range ring from Inmarsat-3F1 sub-satellite point $(\phi_s, \lambda_s) = (+1.60^\circ, 64.53^\circ\text{E})$ at angular radius $\psi = 44.90^\circ$ (matching published ATSB 7th-arc locus: 26°S/101.2°E, 30°S/98.0°E, 34.5°S/93.0°E, 38°S/87.4°E, 40°S/83.0°E).
   - Candidate crash-latitude grid: $\phi_0 \in [-40.0^\circ, -25.0^\circ]$ in $0.5^\circ$ steps ($K = 31$ grid points; uniform prior $P(\phi_0) = 1/31$).
   - Target beaching site: Réunion Island $(\phi_R, \lambda_R) = (-21.10^\circ, 55.50^\circ\text{E})$ on Day 508 (2015-07-29).

4. **Published Barnacle $\delta^{18}\text{O}$–SST & Growth Equations**
   - **Killingley & Newman (1982)** (*J. Mar. Res.*):
     $$T(^\circ\text{C}) = 22.14 - 4.37(\delta_c - \delta_w) + 0.07(\delta_c - \delta_w)^2$$
   - **Al-Qattan, Herbert, Spero, McCarthy, McGeady, Tao & Power (2023)** (*AGU Advances* 4(4), e2023AV000915) *Lepas anatifera* experimental paleothermometer:
     - Linearized calcite fractionation slope $-0.229\,\text{‰}/^\circ\text{C}$ ($4.37\,^\circ\text{C}/\text{‰}$), with vital offset $\Delta_{\text{vital}} \approx +1.3\,\text{‰}$ relative to inorganic equilibrium calcite and calibration uncertainty $\sigma_{\text{cal}} = 0.6^\circ\text{C}$ marginalized in Model C.
   - **Temperature-dependent shell growth law (*Lepas anatifera*, Poupin 2015 / Al-Qattan et al. 2023):**
     $$\frac{dL}{dt} = r_0 \, Q_{10}^{(T(t) - T_{\text{ref}})/10} \left(1 - \frac{L}{L_{\max}}\right), \quad T_{\text{ref}} = 22^\circ\text{C}, \; L_{\max} = 40\,\text{mm}.$$

---

## 2. Three Independent Inversion Models

### Model A — Forward Lagrangian SST-Trajectory Matching (Climatology + OISST Anomalies)
- Generates $M = 200$ stochastic 2D Lagrangian trajectories per candidate crash latitude $\phi_0$ (6,200 trajectories total across 31 latitudes) from $(\phi_0, \lambda_{\text{arc}}(\phi_0))$ at $t = 0$ (2014-03-08) to Réunion $(-21.1^\circ, 55.5^\circ\text{E})$ at $t = 508$ (2015-07-29), using a parameterized SIO subtropical gyre velocity field (West Australian Current, South Indian Ocean Current, South Equatorial Current, subtropical gyre recirculation + Brownian eddy diffusion + windage perturbation) bridged to reach Réunion within capture radius $R = 3.0^\circ$.
- Extracts daily SST along each trajectory from NOAA OISST v2.1 (`clim(t) + anom(t)`), and evaluates exact profile log-likelihood against observed barnacle SST($t$) over the barnacle's growth window $[t_{\text{attach}}, 508]$ with measurement + sub-grid variance $\sigma_{\text{eff}}^2 = \sigma_{\text{obs}}^2 + \sigma_{\text{eddy}}^2$.
- Posterior $P_A(\phi_0 \mid D) \propto \frac{1}{M} \sum_{m=1}^M \exp(\ell_{m}(\phi_0))$.

### Model B — Non-Parametric Monotonic-Latitude Thermal-Envelope Likelihood
- Completely drift-velocity-free (no circulation model).
- For each $\phi_0 \in [-40^\circ, -25^\circ]$, samples 400 smooth non-parametric paths (monotonic and gyre-curved corridors within the SIO basin) connecting $(\phi_0, \lambda_{\text{arc}}(\phi_0))$ to Réunion over $t \in [0, 508]$, and extracts the 2014–2015 OISST thermal summary distribution $\mathbf{s} = (T_{\min}, T_{\max}, T_{\text{mean}}, T_{\text{early}}, T_{\text{late}})$ over the shell's active growth interval $[t_{\text{attach}}, 508]$.
- Evaluates a non-parametric multivariate Gaussian-kernel density (KDE) likelihood on $\mathbf{s}_{\text{obs}}$ given the corridor ensemble at each $\phi_0$. Explicitly tests how much latitude information resides purely in seasonal OISST thermal envelopes without assuming ocean currents.

### Model C — Bayesian Hierarchical Growth-Rate + $\delta^{18}\text{O}_w$–Salinity Nuisance Model
- Operates directly in measured shell oxygen isotope space $\delta^{18}\text{O}_c(x_i)$ vs. shell capitulum distance $x_i \in [0, L]$ (NOT pre-inverted SST).
- Explicitly integrates over physical nuisance parameters:
  1. Spatial seawater $\delta^{18}\text{O}_w(\phi(t), \lambda(t))$ from NASA GISS LeGrande & Schmidt (2006) + basin-scale salinity/evaporation perturbation $\epsilon_w \sim \mathcal{N}(0, 0.15^2)\,\text{‰}$,
  2. Barnacle attachment delay $\tau_{\text{delay}} = t_{\text{attach}} - t_{\text{crash}}$ (marginalized over prior appropriate to shell age/length),
  3. Thermal growth-rate nonlinearity $Q_{10} \in \{1.0, 1.4, 1.8, 2.2\}$ mapping shell position $x_i$ nonlinearly to calendar day $t(x_i)$,
  4. Sub-surface (0.5–2 m flaperon keel depth) vs. satellite skin SST offset $\delta T_{\text{sub}} \sim \mathcal{N}(-0.2, 0.3^2)\,^\circ\text{C}$,
  5. Calibration intercept uncertainty $\epsilon_{\text{cal}} \sim \mathcal{N}(0, 0.6^2)\,^\circ\text{C}$.
- Marginalizes all nuisance parameters via Monte Carlo / quadrature integration to produce exact Bayesian posterior $P_C(\phi_0 \mid \delta^{18}\text{O}_c)$ and log marginal likelihood $\log Z(\phi_0)$ for goodness-of-fit / null rejection.

---

## 3. Pre-Registered Control & Injection Pass Gates (MANDATORY BEFORE UNBLINDING)

All 4,000+ synthetic/null trials are run on M4 BEFORE scoring any real Réunion flaperon barnacle data:

1. **Synthetic Planted Crash-Latitude Injections ($N = 2,000$ total):**
   - 500 planted synthetic barnacle shell records at each of **26°S, 30°S, 34.5°S, 38°S** (split 250 full-drift shells [age 420–490 days, $\tau_{\text{delay}} \in [18, 88]$ d] and 250 late-colonizing A2-G1-like shells [age 154 days, $\tau_{\text{delay}} = 354$ d]).
   - Generated with realistic $\delta^{18}\text{O}_c$ analytical noise ($\sigma = 0.12\,\text{‰} \approx 0.52^\circ\text{C}$), true GISS $\delta^{18}\text{O}_w(\phi, \lambda)$, nonlinear $Q_{10}$ growth, and sub-surface offset.
   - **Gate 1 (Full-drift recovery):** Winning model(s) must achieve **MAE $\le 2.5^\circ$**, **90% CI empirical coverage $\in [0.80, 0.98]$**, and **pairwise classification accuracy $\ge 80\%$** between 26°S vs 34.5°S and 30°S vs 38°S.
   - **Gate 2 (Short-shell 154-day calibration honesty):** For 154-day late-colonizing shells, 90% CI empirical coverage must remain $\ge 0.80$ (models must honestly widen posteriors rather than falsely over-constrain crash latitude).

2. **Null Controls ($N = 2,000$ total):**
   - **1,000 scrambled-season nulls:** Synthetic SIO trajectories paired with circularly shifted/scrambled OISST calendar days (breaking the 2014–2015 seasonal phase).
   - **1,000 wrong-ocean nulls:** Synthetic shells generated from North Atlantic OISST v2.1 trajectories (`10°N–45°N`, `75°W–5°W`, same dates) and scored against the SIO 7th-arc models.
   - **Gate 3 (Null rejection):** Using the pre-registered goodness-of-fit metric (posterior-predictive standardized RMSE / log marginal likelihood threshold calibrated on SIO injections at 5% false-rejection rate), models must reject **$\ge 90\%$ of wrong-ocean nulls** and achieve **AUROC $\ge 0.85$** separating matched SIO injections from scrambled-season nulls.

---

## 4. Real Target Unblinding Plan (Executed ONLY After Gates 1–3 Pass)

After committing this `FREEZE.md` and passing Gates 1–3, we will unblind and score:
1. **Target 1 — Al-Qattan et al. (2023) specimen A2-G1** (*Lepas anatifera*, ~154 days growth ending 2015-07-29 at Réunion; published $\delta^{18}\text{O}$-reconstructed thermal trajectory cooling from ~27°C to ~23–25°C, terminal ~24.5°C).
2. **Target 2 — ATSB Appendix F / De Deckker (2016) larger flaperon barnacle thermal sequence** (24°C → 18°C → 25°C extended-drift profile, testing full-drift discriminability when cooler southern water ~18°C is recorded).
3. **Target 3 — Joint (A2-G1 + Extended-Drift) Posterior** & sensitivity to exact calibration equation (Killingley & Newman 1982 vs. Al-Qattan et al. 2023).
