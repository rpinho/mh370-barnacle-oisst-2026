"""Three independent Bayesian inversion models for Réunion flaperon barnacle SST / d18O records.

Model A: Forward Lagrangian SST-Trajectory Matching (SIO subtropical gyre + OISST climatology & anomalies)
Model B: Non-Parametric Monotonic-Latitude Thermal-Envelope Likelihood (drift-velocity-free KDE)
Model C: Bayesian Hierarchical Growth-Rate (Q10) + GISS d18O_sw-Salinity Nuisance Model (raw d18O_c space)
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.special import logsumexp

from .physics import (
    CANDIDATE_LATS,
    REUNION_LAT,
    REUNION_LON,
    TOTAL_DRIFT_DAYS,
    OceanGrid,
    d18o_from_sst_killingley,
    map_shell_fraction_to_days,
    seventh_arc_lon,
    sst_from_d18o_killingley,
)


@dataclass
class BarnacleRecord:
    """Observed or synthetic barnacle sclerochronology record."""

    u_frac: np.ndarray  # Fractional shell positions in [0, 1] (0 = earliest growth, 1 = beaching)
    d18o_c: np.ndarray  # Measured calcite d18O (VPDB ‰)
    nominal_age_days: int  # Estimated shell growth duration prior to Day 508 (e.g. 154 or 450)
    age_sigma_days: float = 25.0  # Prior uncertainty on attachment timing (days)
    sigma_d18o: float = 0.12  # Analytical isotope precision (‰; ~0.52°C)
    assumed_d18o_w: float = 0.45  # Reference seawater d18O (VSMOW ‰) for SST-space models A & B
    label: str = "unnamed"

    @property
    def sst_naive(self) -> np.ndarray:
        """Naive SST inversion assuming constant seawater d18O_w (used by SST-space Models A & B)."""
        return np.asarray(sst_from_d18o_killingley(self.d18o_c, self.assumed_d18o_w), dtype=np.float64)


@dataclass
class PosteriorResult:
    """Standardized posterior output across all three models."""

    model_name: str
    lats: np.ndarray
    log_lik: np.ndarray
    posterior: np.ndarray
    mean_lat: float
    sd_lat: float
    map_lat: float
    ci90_low: float
    ci90_high: float
    log_evidence: float  # log marginal likelihood P(D) for goodness-of-fit / null rejection
    best_rmse: float  # best-fit residual RMSE (in °C for A/B, ‰ for C)


def summarize_posterior(
    model_name: str,
    lats: np.ndarray,
    log_lik: np.ndarray,
    best_rmse: float,
) -> PosteriorResult:
    """Convert per-latitude log-likelihood vector into normalized posterior + summary stats."""
    log_z = float(logsumexp(log_lik) - np.log(len(lats)))
    log_post = log_lik - logsumexp(log_lik)
    post = np.exp(log_post)
    mean_lat = float(np.sum(lats * post))
    sd_lat = float(np.sqrt(np.maximum(np.sum(((lats - mean_lat) ** 2) * post), 1e-12)))
    map_lat = float(lats[int(np.argmax(post))])
    cdf = np.cumsum(post)
    ci90_low = float(np.interp(0.05, cdf, lats))
    ci90_high = float(np.interp(0.95, cdf, lats))
    return PosteriorResult(
        model_name=model_name,
        lats=lats.copy(),
        log_lik=log_lik.copy(),
        posterior=post,
        mean_lat=mean_lat,
        sd_lat=sd_lat,
        map_lat=map_lat,
        ci90_low=ci90_low,
        ci90_high=ci90_high,
        log_evidence=log_z,
        best_rmse=float(best_rmse),
    )


def _sio_gyre_velocity_deg_per_day(lat: np.ndarray, lon: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Parameterized Southern Indian Ocean subtropical gyre surface drift (deg/day).

    Captures:
      - South Equatorial Current (SEC): strong westward flow in 12°S–24°S
      - West Australian Current / eastern gyre limb: northward flow east of 85°E
      - South Indian Ocean Current (SIOC): eastward zonal flow south of 34°S
      - Subtropical gyre clockwise/anticyclonic recirculation around (~30°S, 80°E)
    """
    # Center of SIO subtropical gyre near (-29.5°S, 82°E)
    dlat = lat - (-29.5)
    dlon = lon - 82.0
    # Anticyclonic (counter-clockwise in Southern Hemisphere) gyre streamfunction
    # North of gyre center (dlat > 0): westward (u < 0); South (dlat < 0): eastward (u > 0)
    # East of gyre center (dlon > 0): northward (v > 0); West (dlon < 0): southward/westward
    u = -0.012 * dlat - 0.045 * np.exp(-((lat + 19.5) / 5.5) ** 2) + 0.035 * np.exp(-((lat + 38.5) / 4.5) ** 2)
    v = 0.0045 * dlon * np.exp(-((lat + 30.0) / 10.0) ** 2)
    # Clamp velocities to physically realistic surface drift speeds (< ~0.25 deg/day ~ 0.3 m/s)
    u = np.clip(u, -0.25, 0.18)
    v = np.clip(v, -0.15, 0.18)
    return v, u  # (dlat/dt, dlon/dt)


def simulate_lagrangian_ensemble(
    grid: OceanGrid,
    lats_arc: np.ndarray = CANDIDATE_LATS,
    n_members: int = 200,
    seed: int = 20140308,
    eddy_sigma_deg: float = 0.028,
    windage_scale: float = 0.006,
) -> dict[str, np.ndarray]:
    """Simulate M stochastic SIO subtropical-gyre Lagrangian trajectories per 7th-arc latitude.

    All trajectories start at (phi_0, lon_arc(phi_0)) on Day 0 (2014-03-08) and are Doob-bridged
    to reach Réunion Island (-21.1°S, 55.5°E) on Day 508 (2015-07-29) within capture dispersion.
    Uses physically bounded Ornstein-Uhlenbeck (AR(1)) eddy velocity perturbations (tau_eddy ~ 14 days).
    """
    rng = np.random.default_rng(seed)
    n_lat = len(lats_arc)
    n_days = TOTAL_DRIFT_DAYS + 1  # 509 days (0..508)
    days = np.arange(n_days, dtype=np.int64)

    traj_lat = np.zeros((n_lat, n_members, n_days), dtype=np.float32)
    traj_lon = np.zeros((n_lat, n_members, n_days), dtype=np.float32)
    traj_sst = np.zeros((n_lat, n_members, n_days), dtype=np.float32)
    traj_anom = np.zeros((n_lat, n_members, n_days), dtype=np.float32)
    traj_d18o_sw = np.zeros((n_lat, n_members, n_days), dtype=np.float32)

    ou_phi = np.exp(-1.0 / 14.0)  # 14-day mesoscale eddy velocity decorrelation
    ou_innov = np.sqrt(1.0 - ou_phi ** 2)

    for k, phi0 in enumerate(lats_arc):
        lon0 = seventh_arc_lon(float(phi0))
        cur_lat = np.full(n_members, phi0, dtype=np.float64)
        cur_lon = np.full(n_members, lon0, dtype=np.float64)
        # Per-member mild persistent windage / leeway perturbation
        wind_v = rng.normal(0.0, windage_scale, size=n_members)
        wind_u = rng.normal(0.0, windage_scale, size=n_members)
        eddy_v = rng.normal(0.0, eddy_sigma_deg, size=n_members)
        eddy_u = rng.normal(0.0, eddy_sigma_deg, size=n_members)
        # End-point Réunion capture jitter (~0.6 deg capture radius)
        target_lat = REUNION_LAT + rng.normal(0.0, 0.5, size=n_members)
        target_lon = REUNION_LON + rng.normal(0.0, 0.5, size=n_members)

        traj_lat[k, :, 0] = cur_lat
        traj_lon[k, :, 0] = cur_lon

        for t in range(1, n_days):
            rem = float(n_days - t)
            v_gyre, u_gyre = _sio_gyre_velocity_deg_per_day(cur_lat, cur_lon)
            # OU correlated mesoscale eddy velocity
            eddy_v = ou_phi * eddy_v + ou_innov * rng.normal(0.0, eddy_sigma_deg, size=n_members)
            eddy_u = ou_phi * eddy_u + ou_innov * rng.normal(0.0, eddy_sigma_deg, size=n_members)

            # Doob bridge pull toward Réunion
            bridge_weight = 1.0 / rem
            pull_v = (target_lat - cur_lat) * bridge_weight
            pull_u = (target_lon - cur_lon) * bridge_weight
            gyre_alpha = min(1.0, rem / 160.0)
            eddy_amp = min(1.0, np.sqrt(rem / 60.0))

            dv = gyre_alpha * (0.65 * v_gyre + wind_v) + pull_v * (1.0 - 0.35 * gyre_alpha) + eddy_amp * eddy_v
            du = gyre_alpha * (0.65 * u_gyre + wind_u) + pull_u * (1.0 - 0.35 * gyre_alpha) + eddy_amp * eddy_u

            cur_lat = np.clip(cur_lat + dv, -44.5, -10.5)
            cur_lon = np.clip(cur_lon + du, 46.0, 114.0)
            traj_lat[k, :, t] = cur_lat
            traj_lon[k, :, t] = cur_lon

        # Sample OISST (sst, anom) and GISS d18O_sw along all trajectories for this latitude
        day_grid = np.broadcast_to(days[None, :], (n_members, n_days))
        sst_k, anom_k = grid.sample_sst(day_grid, traj_lat[k], traj_lon[k])
        d18o_k = grid.sample_d18o_sw(traj_lat[k], traj_lon[k])
        traj_sst[k] = sst_k.astype(np.float32)
        traj_anom[k] = anom_k.astype(np.float32)
        traj_d18o_sw[k] = d18o_k.astype(np.float32)

    return {
        "lats_arc": lats_arc.astype(np.float64),
        "lat": traj_lat,
        "lon": traj_lon,
        "sst": traj_sst,
        "anom": traj_anom,
        "d18o_sw": traj_d18o_sw,
    }


def simulate_nonparametric_corridors(
    grid: OceanGrid,
    lats_arc: np.ndarray = CANDIDATE_LATS,
    n_corridors: int = 400,
    seed: int = 20150729,
) -> dict[str, np.ndarray]:
    """Generate drift-velocity-free smooth random corridors from 7th-arc latitudes to Réunion (for Model B).

    Uses pure random Fourier/sinusoidal bridge curves (NO ocean circulation velocity field) spanning
    monotonic latitude transitions and subtropical detours within the SIO domain.
    """
    rng = np.random.default_rng(seed)
    n_lat = len(lats_arc)
    n_days = TOTAL_DRIFT_DAYS + 1
    days = np.arange(n_days, dtype=np.int64)
    tau = days / float(TOTAL_DRIFT_DAYS)  # [0, 1]

    # Basis functions vanishing at tau=0 and tau=1
    b1 = np.sin(np.pi * tau)
    b2 = np.sin(2.0 * np.pi * tau)
    b3 = np.sin(3.0 * np.pi * tau)

    cor_sst = np.zeros((n_lat, n_corridors, n_days), dtype=np.float32)
    for k, phi0 in enumerate(lats_arc):
        lon0 = seventh_arc_lon(float(phi0))
        # Power-law progress p in [0.6, 1.8] allows early vs late northward progression
        p_lat = rng.uniform(0.6, 1.8, size=(n_corridors, 1))
        p_lon = rng.uniform(0.6, 1.8, size=(n_corridors, 1))
        base_lat = phi0 + (REUNION_LAT - phi0) * (tau[None, :] ** p_lat)
        base_lon = lon0 + (REUNION_LON - lon0) * (tau[None, :] ** p_lon)

        # Smooth non-parametric excursions (monotonic-biased + occasional gyre dip)
        a1 = rng.normal(0.0, 3.5, size=(n_corridors, 1))
        a2 = rng.normal(0.0, 2.0, size=(n_corridors, 1))
        a3 = rng.normal(0.0, 1.0, size=(n_corridors, 1))
        c_lat = np.clip(base_lat + a1 * b1[None, :] + a2 * b2[None, :] + a3 * b3[None, :], -44.0, -11.0)

        o1 = rng.normal(0.0, 6.0, size=(n_corridors, 1))
        o2 = rng.normal(0.0, 3.5, size=(n_corridors, 1))
        c_lon = np.clip(base_lon + o1 * b1[None, :] + o2 * b2[None, :], 46.5, 113.5)

        day_grid = np.broadcast_to(days[None, :], (n_corridors, n_days))
        sst_k, _ = grid.sample_sst(day_grid, c_lat, c_lon)
        cor_sst[k] = sst_k.astype(np.float32)

    return {"lats_arc": lats_arc.astype(np.float64), "sst": cor_sst}


def _build_ar1_cholesky(
    u_frac: np.ndarray,
    duration_days: float,
    sigma_obs: float,
    sigma_eddy: float,
    sigma_eta: float = 0.0,
    tau_corr_days: float = 55.0,
) -> tuple[np.ndarray, float]:
    """Build exact Cholesky factor L of Sigma = sigma_obs^2 I + sigma_eddy^2 R(tau) + sigma_eta^2 11^T.

    Returns (L_inv_T, log_norm_const) so quadratic form for residual r (..., N) is ||r @ L_inv_T||^2.
    """
    n = len(u_frac)
    dt = np.abs(u_frac[:, None] - u_frac[None, :]) * max(float(duration_days), 1.0)
    corr = np.exp(-dt / max(tau_corr_days, 1.0))
    cov = (sigma_obs ** 2) * np.eye(n) + (sigma_eddy ** 2) * corr + (sigma_eta ** 2) * np.ones((n, n))
    L = np.linalg.cholesky(cov)
    log_det = 2.0 * float(np.sum(np.log(np.diag(L))))
    const_term = -0.5 * (n * np.log(2.0 * np.pi) + log_det)
    L_inv_T = np.linalg.solve(L, np.eye(n)).T  # (N, N) so r @ L_inv_T = L^{-1} r
    return L_inv_T, const_term


class ForwardLagrangianModel:
    """Model A: Forward Lagrangian SST-Trajectory Matching (climatology + OISST anomalies, AR(1) eddy cov)."""

    def __init__(
        self,
        ensemble: dict[str, np.ndarray],
        sigma_eddy_c: float = 1.15,
        tau_corr_days: float = 55.0,
        use_anomalies: bool = True,
    ):
        self.lats = ensemble["lats_arc"]
        self.sst = ensemble["sst"] if use_anomalies else (ensemble["sst"] - ensemble["anom"])
        self.sigma_eddy_c = sigma_eddy_c
        self.tau_corr_days = tau_corr_days

    def invert(self, rec: BarnacleRecord) -> PosteriorResult:
        y_obs = rec.sst_naive  # (N,)
        n_pts = len(y_obs)
        sigma_obs_c = 4.37 * rec.sigma_d18o

        # Attachment day grid around nominal_age_days
        t_nom = int(np.clip(TOTAL_DRIFT_DAYS - rec.nominal_age_days, 0, TOTAL_DRIFT_DAYS - 10))
        offsets = np.array([-30, -15, 0, 15, 30], dtype=np.int64)
        t_grid = np.unique(np.clip(t_nom + offsets, 0, TOTAL_DRIFT_DAYS - 10))
        log_prior_t = -0.5 * ((t_grid - t_nom) / max(rec.age_sigma_days, 10.0)) ** 2
        log_prior_t -= logsumexp(log_prior_t)

        L_inv_T, const_term = _build_ar1_cholesky(
            rec.u_frac,
            duration_days=float(rec.nominal_age_days),
            sigma_obs=sigma_obs_c,
            sigma_eddy=self.sigma_eddy_c,
            sigma_eta=0.0,
            tau_corr_days=self.tau_corr_days,
        )

        n_lat, n_mem, _ = self.sst.shape
        ll_t_all = np.zeros((n_lat, len(t_grid)), dtype=np.float64)
        best_rmse = np.inf

        for ti, t_att in enumerate(t_grid):
            idx = np.rint(t_att + rec.u_frac * (TOTAL_DRIFT_DAYS - t_att)).astype(np.int64)
            idx = np.clip(idx, 0, TOTAL_DRIFT_DAYS)
            pred = self.sst[:, :, idx].astype(np.float64)  # (K, M, N)
            resid = np.ascontiguousarray(pred - y_obs[None, None, :], dtype=np.float64)
            rmse_min = float(np.sqrt(np.min(np.mean(resid ** 2, axis=2))))
            if rmse_min < best_rmse:
                best_rmse = rmse_min
            whitened = resid @ L_inv_T  # (K, M, N)
            quad = np.sum(whitened ** 2, axis=2)  # (K, M)
            ll_mem = const_term - 0.5 * quad
            ll_t_all[:, ti] = logsumexp(ll_mem, axis=1) - np.log(n_mem) + log_prior_t[ti]

        log_lik = logsumexp(ll_t_all, axis=1)
        return summarize_posterior("Model_A_Lagrangian", self.lats, log_lik, best_rmse)


class ThermalEnvelopeModel:
    """Model B: Drift-Velocity-Free Non-Parametric Monotonic-Latitude Thermal-Envelope KDE."""

    def __init__(self, corridors: dict[str, np.ndarray]):
        self.lats = corridors["lats_arc"]
        self.sst = corridors["sst"]  # (K, M_B, 509)

    @staticmethod
    def _summary_vector(series: np.ndarray) -> np.ndarray:
        """Compute 6D thermal envelope summary: (T_min, T_max, T_mean, T_early, T_mid, T_late)."""
        n = series.shape[-1]
        q = max(1, n // 4)
        m0 = max(0, n // 2 - q // 2)
        m1 = min(n, m0 + q)
        t_min = np.min(series, axis=-1)
        t_max = np.max(series, axis=-1)
        t_mean = np.mean(series, axis=-1)
        t_early = np.mean(series[..., :q], axis=-1)
        t_mid = np.mean(series[..., m0:m1], axis=-1)
        t_late = np.mean(series[..., -q:], axis=-1)
        return np.stack([t_min, t_max, t_mean, t_early, t_mid, t_late], axis=-1)

    def invert(self, rec: BarnacleRecord) -> PosteriorResult:
        y_obs = rec.sst_naive
        s_obs = self._summary_vector(y_obs)  # (6,)
        t_att = int(np.clip(TOTAL_DRIFT_DAYS - rec.nominal_age_days, 0, TOTAL_DRIFT_DAYS - 10))
        idx = np.rint(t_att + rec.u_frac * (TOTAL_DRIFT_DAYS - t_att)).astype(np.int64)
        idx = np.clip(idx, 0, TOTAL_DRIFT_DAYS)

        n_lat, n_cor, _ = self.sst.shape
        log_lik = np.zeros(n_lat, dtype=np.float64)
        best_rmse = np.inf
        bw_floor = np.array([0.85, 0.85, 0.65, 0.90, 0.85, 0.90], dtype=np.float64)

        for k in range(n_lat):
            seg = self.sst[k][:, idx]  # (M_B, N)
            s_cor = self._summary_vector(seg)  # (M_B, 6)
            std_k = np.std(s_cor, axis=0) * (n_cor ** (-1.0 / 10.0))
            bw = np.sqrt(std_k ** 2 + bw_floor ** 2)
            diff = (s_cor - s_obs[None, :]) / bw[None, :]
            sq_dist = np.sum(diff ** 2, axis=1)
            rmse_min = float(np.sqrt(np.min(np.mean((s_cor - s_obs[None, :]) ** 2, axis=1))))
            if rmse_min < best_rmse:
                best_rmse = rmse_min
            ll_mem = -0.5 * sq_dist - np.sum(np.log(np.sqrt(2.0 * np.pi) * bw))
            log_lik[k] = float(logsumexp(ll_mem) - np.log(n_cor))

        return summarize_posterior("Model_B_ThermalEnvelope", self.lats, log_lik, best_rmse)


class HierarchicalIsotopeModel:
    """Model C: Bayesian Hierarchical Growth-Rate (Q10) + GISS d18O_sw-Salinity Nuisance Model.

    Operates directly in raw d18O_c(u_i) space with exact Cholesky marginalization over:
      - Mesoscale AR(1) temporal autocorrelation (tau_corr = 55 days)
      - Correlated shell-level systematic nuisance offsets:
          * Seawater d18O_w basin/salinity perturbation (sigma_w = 0.15 ‰)
          * Paleotemperature calibration intercept uncertainty (sigma_cal = 0.60 °C -> 0.137 ‰)
          * Sub-surface vs skin SST offset (mean -0.20 °C, sigma = 0.30 °C -> 0.069 ‰)
    """

    def __init__(
        self,
        ensemble: dict[str, np.ndarray],
        q10_grid: tuple[float, ...] = (1.0, 1.4, 1.8, 2.2),
        subsurface_bias_c: float = -0.20,
        sigma_subsurface_c: float = 0.30,
        sigma_cal_c: float = 0.60,
        sigma_d18o_w: float = 0.15,
        sigma_eddy_c: float = 1.05,
        tau_corr_days: float = 55.0,
    ):
        self.lats = ensemble["lats_arc"]
        self.sst = ensemble["sst"]  # (K, M, 509)
        self.d18o_sw = ensemble["d18o_sw"]  # (K, M, 509)
        self.q10_grid = q10_grid
        self.subsurface_bias_c = subsurface_bias_c
        self.tau_corr_days = tau_corr_days
        # Total correlated shell-level nuisance std in d18O_c units (‰)
        slope = 4.37
        self.sigma_eta_permil = float(
            np.sqrt(sigma_d18o_w ** 2 + (sigma_cal_c / slope) ** 2 + (sigma_subsurface_c / slope) ** 2)
        )
        self.sigma_eddy_permil = float(sigma_eddy_c / slope)
        self._u_grid = np.linspace(0.0, 1.0, 65, dtype=np.float64)
        self._d18o_full = d18o_from_sst_killingley(
            self.sst.astype(np.float64) + self.subsurface_bias_c, self.d18o_sw.astype(np.float64)
        ).astype(np.float32)
        self._cache: dict[tuple[int, float], np.ndarray] = {}

    def _get_pred_grid(self, t_att: int, q10: float) -> np.ndarray:
        """Return precomputed d18O_c predictions of shape (K, M, 65) on self._u_grid."""
        t_q = int(np.clip(round(t_att / 10.0) * 10, 0, TOTAL_DRIFT_DAYS - 10))
        key = (t_q, float(q10))
        if key in self._cache:
            return self._cache[key]
        n_lat, n_mem, _ = self.sst.shape
        l_days = self.sst.shape[2] - t_q
        day_axis = np.arange(l_days, dtype=np.float64)
        out = np.empty((n_lat, n_mem, len(self._u_grid)), dtype=np.float32)

        for k in range(n_lat):
            seg_sst = self.sst[k, :, t_q:].astype(np.float64) + self.subsurface_bias_c
            seg_d18o = self._d18o_full[k, :, t_q:].astype(np.float64)
            # Exact von Bertalanffy integration matching src.physics.shell_length_curve (r0=0.11, l_max=42.0)
            rates = 0.11 * (q10 ** ((seg_sst - 22.0) / 10.0))
            length = np.zeros_like(seg_sst)
            for i in range(1, l_days):
                dl = rates[:, i - 1] * np.maximum(1.0 - length[:, i - 1] / 42.0, 0.05)
                length[:, i] = np.minimum(length[:, i - 1] + dl, 42.0 * 0.999)
            norm_l = length / np.maximum(length[:, -1:], 1e-9)
            for m in range(n_mem):
                t_u = np.interp(self._u_grid, norm_l[m], day_axis)
                out[k, m] = np.interp(t_u, day_axis, seg_d18o[m]).astype(np.float32)

        self._cache[key] = out
        return out

    def invert(self, rec: BarnacleRecord) -> PosteriorResult:
        y_obs = np.asarray(rec.d18o_c, dtype=np.float64)
        L_inv_T, const_term = _build_ar1_cholesky(
            rec.u_frac,
            duration_days=float(rec.nominal_age_days),
            sigma_obs=rec.sigma_d18o,
            sigma_eddy=self.sigma_eddy_permil,
            sigma_eta=self.sigma_eta_permil,
            tau_corr_days=self.tau_corr_days,
        )

        t_nom = int(np.clip(TOTAL_DRIFT_DAYS - rec.nominal_age_days, 0, TOTAL_DRIFT_DAYS - 10))
        offsets = np.array([-30, -15, 0, 15, 30], dtype=np.int64)
        t_grid = np.unique(np.clip(t_nom + offsets, 0, TOTAL_DRIFT_DAYS - 10))
        log_prior_t = -0.5 * ((t_grid - t_nom) / max(rec.age_sigma_days, 10.0)) ** 2
        log_prior_t -= logsumexp(log_prior_t)

        u_scaled = np.clip(rec.u_frac, 0.0, 1.0) * (len(self._u_grid) - 1)
        i0 = np.minimum(u_scaled.astype(np.int64), len(self._u_grid) - 2)
        w1 = (u_scaled - i0).astype(np.float64)
        w0 = 1.0 - w1

        n_lat, n_mem, _ = self.sst.shape
        best_rmse = np.inf

        ll_t_all = np.zeros((n_lat, len(t_grid)), dtype=np.float64)
        for ti, t_att in enumerate(t_grid):
            ll_q_all = np.zeros((n_lat, len(self.q10_grid)), dtype=np.float64)
            for qi, q10 in enumerate(self.q10_grid):
                grid_d18o = self._get_pred_grid(int(t_att), float(q10))  # (K, M, 65)
                pred_all = (
                    grid_d18o[:, :, i0].astype(np.float64) * w0[None, None, :]
                    + grid_d18o[:, :, i0 + 1].astype(np.float64) * w1[None, None, :]
                )
                resid = np.ascontiguousarray(pred_all - y_obs[None, None, :], dtype=np.float64)  # (K, M, N)
                rmse_min = float(np.sqrt(np.min(np.mean(resid ** 2, axis=2))))
                if rmse_min < best_rmse:
                    best_rmse = rmse_min
                whitened = resid @ L_inv_T  # (K, M, N)
                quad = np.sum(whitened ** 2, axis=2)  # (K, M)
                ll_mem = const_term - 0.5 * quad
                ll_q_all[:, qi] = logsumexp(ll_mem, axis=1) - np.log(n_mem)
            ll_t_all[:, ti] = logsumexp(ll_q_all, axis=1) - np.log(len(self.q10_grid)) + log_prior_t[ti]

        log_lik = logsumexp(ll_t_all, axis=1)
        return summarize_posterior("Model_C_Hierarchical", self.lats, log_lik, best_rmse)
