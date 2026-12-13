"""Permanent pytest regression suite for MH370 barnacle d18O / OISST v2.1 Bayesian inversion."""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pytest
from scipy.stats import multivariate_normal

from src.models import (
    BarnacleRecord,
    ForwardLagrangianModel,
    HierarchicalIsotopeModel,
    ThermalEnvelopeModel,
    _build_ar1_cholesky,
    simulate_lagrangian_ensemble,
    simulate_nonparametric_corridors,
)
from src.physics import (
    CANDIDATE_LATS,
    REUNION_LAT,
    REUNION_LON,
    TOTAL_DRIFT_DAYS,
    OceanGrid,
    d18o_from_sst_killingley,
    d18o_from_sst_linear,
    map_shell_fraction_to_days,
    seventh_arc_lon,
    shell_length_curve,
    sst_from_d18o_killingley,
    sst_from_d18o_linear,
)


def test_seventh_arc_geometry_matches_atsb_locus():
    """Verify spherical 7th-arc longitudes match published ATSB locus to within 0.5°."""
    expected = {
        -26.0: 101.2,
        -30.0: 98.0,
        -34.5: 93.0,
        -38.0: 87.4,
        -40.0: 83.0,
    }
    for lat, lon_exp in expected.items():
        lon_got = seventh_arc_lon(lat)
        assert abs(lon_got - lon_exp) < 0.5, f"lat={lat}: got {lon_got:.2f}, expected ~{lon_exp}"


def test_paleotemperature_roundtrip_exact():
    """Forward and inverse Killingley & Newman (1982) and linear equations invert to <1e-10."""
    temps = np.linspace(12.0, 30.0, 37)
    w = np.linspace(-0.3, 0.7, 37)
    d_q = d18o_from_sst_killingley(temps, w)
    t_q = sst_from_d18o_killingley(d_q, w)
    assert np.max(np.abs(t_q - temps)) < 1e-10

    d_l = d18o_from_sst_linear(temps, w)
    t_l = sst_from_d18o_linear(d_l, w)
    assert np.max(np.abs(t_l - temps)) < 1e-10


def test_growth_law_monotonic_and_temperature_sensitive():
    """Warmer water yields faster early growth and nonlinear shell-fraction-to-day mapping."""
    cold_to_warm = np.linspace(15.0, 26.0, 300)
    length = shell_length_curve(cold_to_warm, q10=1.8)
    assert np.all(np.diff(length) > 0)
    assert length[0] == 0.0
    assert 15.0 < length[-1] < 38.0  # Physically realistic Lepas size (not saturated at 99% early)

    u = np.linspace(0.0, 1.0, 21)
    d_q1 = map_shell_fraction_to_days(cold_to_warm, u, t_attach=100, q10=1.0)
    d_q2 = map_shell_fraction_to_days(cold_to_warm, u, t_attach=100, q10=2.0)
    assert d_q1[0] == pytest.approx(100.0)
    assert d_q1[-1] == pytest.approx(399.0)
    # With Q10=2 in cold-to-warm water, mid-shell (u=0.5) occurs LATER in calendar time than Q10=1
    assert d_q2[10] > d_q1[10] + 5.0


def test_sherman_morrison_exact_against_multivariate_normal():
    """Verify Model C's analytical Sherman-Morrison correlated-offset likelihood matches MVN to <1e-10."""
    rng = np.random.default_rng(42)
    n = 25
    resid = rng.normal(0.0, 0.3, size=n)
    sig_pt2 = 0.04
    sig_eta2 = 0.06
    denom = sig_pt2 + n * sig_eta2
    log_det = (n - 1) * np.log(sig_pt2) + np.log(denom)
    const_term = -0.5 * (n * np.log(2.0 * np.pi) + log_det)
    quad = np.sum(resid ** 2) / sig_pt2 - (sig_eta2 * (np.sum(resid) ** 2)) / (sig_pt2 * denom)
    ll_sm = float(const_term - 0.5 * quad)

    cov = sig_pt2 * np.eye(n) + sig_eta2 * np.ones((n, n))
    ll_mvn = float(multivariate_normal.logpdf(resid, mean=np.zeros(n), cov=cov))
    assert abs(ll_sm - ll_mvn) < 1e-10


def test_ar1_cholesky_exact_against_multivariate_normal():
    """Permanent regression test: verify AR(1) + correlated-offset Cholesky likelihood matches MVN to <1e-10."""
    rng = np.random.default_rng(99)
    u = np.linspace(0.02, 0.98, 28)
    dur = 450.0
    sig_obs, sig_eddy, sig_eta, tau = 0.12, 0.24, 0.21, 55.0
    L_inv_T, const_term = _build_ar1_cholesky(u, dur, sig_obs, sig_eddy, sig_eta, tau)
    resid = rng.normal(0.0, 0.3, size=len(u))
    quad = float(np.sum((resid @ L_inv_T) ** 2))
    ll_chol = const_term - 0.5 * quad

    dt = np.abs(u[:, None] - u[None, :]) * dur
    cov = (sig_obs ** 2) * np.eye(len(u)) + (sig_eddy ** 2) * np.exp(-dt / tau) + (sig_eta ** 2) * np.ones((len(u), len(u)))
    ll_mvn = float(multivariate_normal.logpdf(resid, mean=np.zeros(len(u)), cov=cov))
    assert abs(ll_chol - ll_mvn) < 1e-10


def test_opposite_season_null_rejected_by_log_evidence():
    """Permanent regression test: opposite-season thermal profile must score strictly lower log_evidence."""
    grid = _synthetic_ocean_grid()
    ens = simulate_lagrangian_ensemble(grid, CANDIDATE_LATS, n_members=40, seed=101)
    mc = HierarchicalIsotopeModel(ens)
    u = np.linspace(0.02, 0.98, 28)
    idx = np.rint(20 + u * (TOTAL_DRIFT_DAYS - 20)).astype(np.int64)
    k34 = int(np.argmin(np.abs(CANDIDATE_LATS - (-34.5))))
    sst_true = ens["sst"][k34, 0, idx]
    w_true = ens["d18o_sw"][k34, 0, idx]
    # Shift calendar by 182 days (opposite hemisphere seasonal phase)
    idx_opp = (idx + 182) % (TOTAL_DRIFT_DAYS + 1)
    sst_opp, _ = grid.sample_sst(idx_opp, ens["lat"][k34, 0, idx], ens["lon"][k34, 0, idx])

    rec_true = BarnacleRecord(u_frac=u, d18o_c=d18o_from_sst_killingley(sst_true, w_true), nominal_age_days=TOTAL_DRIFT_DAYS - 20)
    rec_opp = BarnacleRecord(u_frac=u, d18o_c=d18o_from_sst_killingley(sst_opp, w_true), nominal_age_days=TOTAL_DRIFT_DAYS - 20)
    assert mc.invert(rec_true).log_evidence > mc.invert(rec_opp).log_evidence + 3.0


def _synthetic_ocean_grid() -> OceanGrid:
    """Create a fast synthetic meridional-gradient OceanGrid for unit tests without external files."""
    n_days = TOTAL_DRIFT_DAYS + 1
    lat = np.linspace(-45.0, -10.0, 71)
    lon = np.linspace(45.0, 115.0, 141)
    days = np.arange(n_days, dtype=np.float64)
    # Realistic Southern Hemisphere SST: warmer north, seasonal peak in Feb/Mar (day 0), trough in Aug (day 165)
    seasonal = 2.5 * np.cos(2.0 * np.pi * (days - 0.0) / 365.25)
    base_lat = 28.0 + 0.65 * (lat + 15.0)  # -15° -> 28°C, -35° -> 15°C, -40° -> 11.75°C
    sst = (base_lat[None, :, None] + seasonal[:, None, None] + np.zeros((1, 1, len(lon)))).astype(np.float32)
    anom = np.zeros_like(sst)
    land_mask = np.ones((len(lat), len(lon)), dtype=bool)
    d18o_sw = (0.55 + 0.025 * (lat + 20.0))[:, None] * np.ones((1, len(lon)))
    return OceanGrid(
        dates=np.array([f"day_{i}" for i in range(n_days)]),
        lat=lat,
        lon=lon,
        sst=sst,
        anom=anom,
        land_mask=land_mask,
        d18o_lat=lat,
        d18o_lon=lon,
        d18o_sw=d18o_sw,
    )


def test_all_three_models_normalize_and_discriminate_north_vs_south():
    """All 3 models return valid normalized posteriors and cleanly separate planted 26°S vs 38°S shells."""
    grid = _synthetic_ocean_grid()
    ens = simulate_lagrangian_ensemble(grid, CANDIDATE_LATS, n_members=40, seed=101)
    cor = simulate_nonparametric_corridors(grid, CANDIDATE_LATS, n_corridors=60, seed=202)
    ma = ForwardLagrangianModel(ens)
    mb = ThermalEnvelopeModel(cor)
    mc = HierarchicalIsotopeModel(ens)

    u = np.linspace(0.02, 0.98, 24)
    idx = np.rint(20 + u * (TOTAL_DRIFT_DAYS - 20)).astype(np.int64)
    k26 = int(np.argmin(np.abs(CANDIDATE_LATS - (-26.0))))
    k38 = int(np.argmin(np.abs(CANDIDATE_LATS - (-38.0))))

    rec26 = BarnacleRecord(
        u_frac=u,
        d18o_c=d18o_from_sst_killingley(ens["sst"][k26, 0, idx], ens["d18o_sw"][k26, 0, idx]),
        nominal_age_days=TOTAL_DRIFT_DAYS - 20,
    )
    rec38 = BarnacleRecord(
        u_frac=u,
        d18o_c=d18o_from_sst_killingley(ens["sst"][k38, 0, idx], ens["d18o_sw"][k38, 0, idx]),
        nominal_age_days=TOTAL_DRIFT_DAYS - 20,
    )

    for mod in (ma, mb, mc):
        r26 = mod.invert(rec26)
        r38 = mod.invert(rec38)
        assert np.isclose(np.sum(r26.posterior), 1.0, atol=1e-9)
        assert np.isclose(np.sum(r38.posterior), 1.0, atol=1e-9)
        assert np.isfinite(r26.log_evidence) and np.isfinite(r38.log_evidence)
        # Planted 26°S must invert strictly north (less negative) of planted 38°S by >= 5°
        assert r26.mean_lat > r38.mean_lat + 5.0, f"{mod}: {r26.mean_lat:.2f} vs {r38.mean_lat:.2f}"


def test_ocean_grid_missing_giss_raises_file_not_found(tmp_path: Path):
    """Permanent regression test (R1): explicit missing giss_npz must raise FileNotFoundError, not silently fallback."""
    oisst_path = tmp_path / "mini_oisst.npz"
    lat = np.array([-30.0, -25.0, -20.0], dtype=np.float32)
    lon = np.array([60.0, 70.0, 80.0], dtype=np.float32)
    sst = np.full((5, 3, 3), 22.0, dtype=np.float32)
    anom = np.zeros_like(sst)
    dates = np.array([f"2014-03-0{i + 1}" for i in range(5)])
    np.savez_compressed(oisst_path, dates=dates, lat=lat, lon=lon, sst=sst, anom=anom)

    # Explicit giss_npz=None (e.g., North Atlantic null grid) must remain allowed
    grid_none = OceanGrid.load(oisst_path, giss_npz=None)
    assert grid_none.d18o_sw is None

    # Explicit non-existent giss_npz must fail loudly rather than substituting constant 0.35‰
    missing_giss = tmp_path / "giss_d18o_sio.npz"
    with pytest.raises(FileNotFoundError):
        OceanGrid.load(oisst_path, giss_npz=missing_giss)


def test_real_oisst_reunion_sst_sanity():
    """If real OISST v2.1 grid is present, verify Réunion July 2015 SST is physically ~23-25°C."""
    root = Path(__file__).resolve().parent.parent
    oisst = root / "data" / "raw" / "oisst_sio_20140308_20150729.npz"
    if not oisst.exists():
        pytest.skip("Real OISST npz not present in this environment")
    grid = OceanGrid.load(oisst, root / "data" / "raw" / "giss_d18o_sio.npz")
    sst_reun, _ = grid.sample_sst(np.array([TOTAL_DRIFT_DAYS]), np.array([REUNION_LAT]), np.array([REUNION_LON]))
    assert 22.0 <= float(sst_reun[0]) <= 26.5, f"Unexpected Réunion 2015-07-29 SST: {sst_reun[0]:.2f}°C"
