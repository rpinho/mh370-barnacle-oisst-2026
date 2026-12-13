"""Core physical geometry, barnacle isotope paleothermometry, growth laws, and ocean grid interpolation."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import numpy as np

# Inmarsat-3F1 7th Arc parameters (2014-03-08 00:19 UTC)
SAT_LAT_DEG = 1.60
SAT_LON_DEG = 64.53
ARC7_RADIUS_DEG = 44.90

# Réunion Island recovery site (2015-07-29, Day 508)
REUNION_LAT = -21.10
REUNION_LON = 55.50
TOTAL_DRIFT_DAYS = 508  # 2014-03-08 (day 0) to 2015-07-29 (day 508)

# Candidate 7th-arc crash latitude grid (25°S to 40°S, 0.5° step, 31 points)
CANDIDATE_LATS = np.linspace(-40.0, -25.0, 31)


def seventh_arc_lon(lat_deg: np.ndarray | float) -> np.ndarray | float:
    """Compute eastern Indian Ocean longitude along the MH370 7th Arc for given latitude(s) in degrees."""
    lat = np.deg2rad(np.asarray(lat_deg, dtype=np.float64))
    phi_s = np.deg2rad(SAT_LAT_DEG)
    psi = np.deg2rad(ARC7_RADIUS_DEG)
    cos_dlon = (np.cos(psi) - np.sin(phi_s) * np.sin(lat)) / (np.cos(phi_s) * np.cos(lat))
    if np.any(np.abs(cos_dlon) > 1.0):
        raise ValueError("Latitude outside 7th-arc spherical range.")
    dlon_deg = np.rad2deg(np.arccos(cos_dlon))
    lon = SAT_LON_DEG + dlon_deg
    return float(lon) if np.ndim(lat_deg) == 0 else lon


def sst_from_d18o_killingley(
    d18o_c: np.ndarray | float,
    d18o_w: np.ndarray | float,
    cal_offset_c: float = 0.0,
) -> np.ndarray | float:
    """Killingley & Newman (1982) Balanomorph Barnacle Paleotemperature Equation (BBPE).

    T (°C) = 22.14 - 4.37 * (d18O_c - d18O_w) + 0.07 * (d18O_c - d18O_w)^2 + cal_offset_c
    """
    diff = np.asarray(d18o_c, dtype=np.float64) - np.asarray(d18o_w, dtype=np.float64)
    t = 22.14 - 4.37 * diff + 0.07 * (diff ** 2) + cal_offset_c
    return float(t) if np.ndim(d18o_c) == 0 and np.ndim(d18o_w) == 0 else t


def d18o_from_sst_killingley(
    sst_c: np.ndarray | float,
    d18o_w: np.ndarray | float,
    cal_offset_c: float = 0.0,
) -> np.ndarray | float:
    """Exact physical inverse of Killingley & Newman (1982) BBPE: (SST, d18O_w) -> d18O_c (VPDB ‰)."""
    t_eff = np.asarray(sst_c, dtype=np.float64) - cal_offset_c
    # 0.07 * x^2 - 4.37 * x + (22.14 - t_eff) = 0, physical root has smaller x
    a, b, c = 0.07, -4.37, 22.14 - t_eff
    disc = np.maximum(b * b - 4.0 * a * c, 0.0)
    diff = (-b - np.sqrt(disc)) / (2.0 * a)
    d18o_c = diff + np.asarray(d18o_w, dtype=np.float64)
    return float(d18o_c) if np.ndim(sst_c) == 0 and np.ndim(d18o_w) == 0 else d18o_c


def sst_from_d18o_linear(
    d18o_c: np.ndarray | float,
    d18o_w: np.ndarray | float,
    intercept_c: float = 22.14,
    slope_c_per_permil: float = 4.37,
) -> np.ndarray | float:
    """Linearized Lepas anatifera paleothermometer (Al-Qattan et al. 2023 form)."""
    diff = np.asarray(d18o_c, dtype=np.float64) - np.asarray(d18o_w, dtype=np.float64)
    t = intercept_c - slope_c_per_permil * diff
    return float(t) if np.ndim(d18o_c) == 0 and np.ndim(d18o_w) == 0 else t


def d18o_from_sst_linear(
    sst_c: np.ndarray | float,
    d18o_w: np.ndarray | float,
    intercept_c: float = 22.14,
    slope_c_per_permil: float = 4.37,
) -> np.ndarray | float:
    """Inverse of linearized Lepas anatifera paleothermometer."""
    d18o_c = (intercept_c - np.asarray(sst_c, dtype=np.float64)) / slope_c_per_permil + np.asarray(
        d18o_w, dtype=np.float64
    )
    return float(d18o_c) if np.ndim(sst_c) == 0 and np.ndim(d18o_w) == 0 else d18o_c


def shell_length_curve(
    sst_daily: np.ndarray,
    q10: float = 1.6,
    r0_mm_per_day: float = 0.11,
    l_max_mm: float = 42.0,
    t_ref_c: float = 22.0,
) -> np.ndarray:
    """Integrate temperature-dependent Lepas anatifera von Bertalanffy shell growth dL/dt.

    Calibrated to Poupin (2015) / Al-Qattan et al. (2023): ~14-19 mm at 154 days, ~28-36 mm at 450 days.
    Returns cumulative shell length L(t) of same shape as sst_daily (starting at L[0] = 0).
    """
    n = len(sst_daily)
    length = np.zeros(n, dtype=np.float64)
    if n <= 1:
        return length
    rates = r0_mm_per_day * (q10 ** ((np.asarray(sst_daily, dtype=np.float64) - t_ref_c) / 10.0))
    for i in range(1, n):
        dl = rates[i - 1] * max(1.0 - length[i - 1] / l_max_mm, 0.05)
        length[i] = min(length[i - 1] + dl, l_max_mm * 0.999)
    return length


def map_shell_fraction_to_days(
    sst_daily: np.ndarray,
    u_frac: np.ndarray,
    t_attach: int,
    q10: float = 1.6,
) -> np.ndarray:
    """Map fractional shell positions u_frac in [0, 1] to fractional calendar days in [t_attach, t_attach + len - 1]."""
    length = shell_length_curve(sst_daily, q10=q10)
    if length[-1] <= 0.0:
        return t_attach + np.asarray(u_frac, dtype=np.float64) * max(len(sst_daily) - 1, 0)
    norm_l = length / length[-1]
    days_rel = np.interp(np.asarray(u_frac, dtype=np.float64), norm_l, np.arange(len(sst_daily), dtype=np.float64))
    return t_attach + days_rel


def fill_nan_nearest_2d(grid2d: np.ndarray) -> np.ndarray:
    """Fill NaN land cells with nearest valid ocean cell (for smooth coastal sampling near Réunion)."""
    from scipy.ndimage import distance_transform_edt

    arr = np.asarray(grid2d, dtype=np.float32)
    mask = ~np.isfinite(arr)
    if not np.any(mask):
        return arr.copy()
    _, indices = distance_transform_edt(mask, return_indices=True)
    return arr[tuple(indices)]


@dataclass
class OceanGrid:
    """Fast bilinear interpolator for daily OISST v2.1 (sst, anom) and GISS d18O_sw."""

    dates: np.ndarray
    lat: np.ndarray
    lon: np.ndarray
    sst: np.ndarray  # (T, nlat, nlon), NaN-filled for coastal robustness
    anom: np.ndarray
    land_mask: np.ndarray  # (nlat, nlon) True where ocean
    d18o_lat: np.ndarray | None = None
    d18o_lon: np.ndarray | None = None
    d18o_sw: np.ndarray | None = None

    @classmethod
    def load(cls, oisst_npz: Path, giss_npz: Path | None = None) -> "OceanGrid":
        d = np.load(oisst_npz, allow_pickle=True)
        sst_raw = d["sst"].astype(np.float32)
        anom_raw = d["anom"].astype(np.float32)
        land_mask = np.isfinite(sst_raw[0])
        # Fill coastal NaNs once using nearest-ocean pixel on the static land mask
        from scipy.ndimage import distance_transform_edt

        _, idx = distance_transform_edt(~land_mask, return_indices=True)
        sst_filled = sst_raw[:, idx[0], idx[1]]
        anom_filled = anom_raw[:, idx[0], idx[1]]
        # Replace any isolated temporal NaN with temporal mean
        bad = ~np.isfinite(sst_filled)
        if np.any(bad):
            sst_filled = np.where(bad, np.nanmean(sst_filled), sst_filled)
        bad_a = ~np.isfinite(anom_filled)
        if np.any(bad_a):
            anom_filled = np.where(bad_a, 0.0, anom_filled)

        d18o_lat = d18o_lon = d18o_sw = None
        if giss_npz is not None:
            giss_path = Path(giss_npz)
            if not giss_path.exists():
                raise FileNotFoundError(
                    f"Required NASA GISS seawater d18O grid not found: {giss_path}. "
                    "Run `python3 -m src.fetch_oisst` to download and parse giss_d18o_sio.npz."
                )
            g = np.load(giss_path)
            d18o_lat = g["lat"].astype(np.float64)
            d18o_lon = g["lon"].astype(np.float64)
            d18o_sw = fill_nan_nearest_2d(g["d18o_sw"]).astype(np.float64)

        return cls(
            dates=d["dates"],
            lat=d["lat"].astype(np.float64),
            lon=d["lon"].astype(np.float64),
            sst=sst_filled,
            anom=anom_filled,
            land_mask=land_mask,
            d18o_lat=d18o_lat,
            d18o_lon=d18o_lon,
            d18o_sw=d18o_sw,
        )

    def sample_sst(
        self, day_idx: np.ndarray, lat_q: np.ndarray, lon_q: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray]:
        """Vectorized bilinear interpolation of (sst, anom) at integer day_idx and float (lat_q, lon_q)."""
        d_i = np.clip(np.asarray(day_idx, dtype=np.int64), 0, self.sst.shape[0] - 1)
        dlat = self.lat[1] - self.lat[0]
        dlon = self.lon[1] - self.lon[0]
        fy = np.clip((np.asarray(lat_q, dtype=np.float64) - self.lat[0]) / dlat, 0.0, len(self.lat) - 1.0001)
        fx = np.clip((np.asarray(lon_q, dtype=np.float64) - self.lon[0]) / dlon, 0.0, len(self.lon) - 1.0001)
        iy = fy.astype(np.int64)
        ix = fx.astype(np.int64)
        wy = fy - iy
        wx = fx - ix

        def interp(field: np.ndarray) -> np.ndarray:
            v00 = field[d_i, iy, ix]
            v01 = field[d_i, iy, ix + 1]
            v10 = field[d_i, iy + 1, ix]
            v11 = field[d_i, iy + 1, ix + 1]
            return (1 - wy) * ((1 - wx) * v00 + wx * v01) + wy * ((1 - wx) * v10 + wx * v11)

        return interp(self.sst), interp(self.anom)

    def sample_d18o_sw(self, lat_q: np.ndarray, lon_q: np.ndarray) -> np.ndarray:
        """Bilinear interpolation of NASA GISS seawater d18O_sw (VSMOW ‰)."""
        if self.d18o_sw is None or self.d18o_lat is None or self.d18o_lon is None:
            return np.full_like(np.asarray(lat_q, dtype=np.float64), 0.35, dtype=np.float64)
        dlat = self.d18o_lat[1] - self.d18o_lat[0]
        dlon = self.d18o_lon[1] - self.d18o_lon[0]
        fy = np.clip((np.asarray(lat_q, dtype=np.float64) - self.d18o_lat[0]) / dlat, 0.0, len(self.d18o_lat) - 1.0001)
        fx = np.clip((np.asarray(lon_q, dtype=np.float64) - self.d18o_lon[0]) / dlon, 0.0, len(self.d18o_lon) - 1.0001)
        iy = fy.astype(np.int64)
        ix = fx.astype(np.int64)
        wy = fy - iy
        wx = fx - ix
        v00 = self.d18o_sw[iy, ix]
        v01 = self.d18o_sw[iy, ix + 1]
        v10 = self.d18o_sw[iy + 1, ix]
        v11 = self.d18o_sw[iy + 1, ix + 1]
        return (1 - wy) * ((1 - wx) * v00 + wx * v01) + wy * ((1 - wx) * v10 + wx * v11)
