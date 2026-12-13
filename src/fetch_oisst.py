"""Fetch fresh public NOAA OISST v2.1 daily SST + anomaly grids and parse NASA GISS d18Osw."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import datetime as dt
import os
import tempfile
import time
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
from scipy.io import netcdf_file

ERDDAP_BASE = "https://coastwatch.pfeg.noaa.gov/erddap/griddap/ncdcOisst21Agg_LonPM180.nc"
GISS_D18O_URL = "https://data.giss.nasa.gov/o18data/calculated_d18O_v1_1.nc"
START_DATE = dt.date(2014, 3, 8)
END_DATE = dt.date(2015, 7, 29)


def date_chunks(start: dt.date, end: dt.date, step_days: int = 60) -> list[tuple[dt.date, dt.date]]:
    chunks = []
    cur = start
    while cur <= end:
        nxt = min(end, cur + dt.timedelta(days=step_days - 1))
        chunks.append((cur, nxt))
        cur = nxt + dt.timedelta(days=1)
    return chunks


def fetch_oisst_basin(
    out_npz: Path,
    lat_min: float,
    lat_max: float,
    lon_min: float,
    lon_max: float,
    stride: int = 2,
) -> None:
    if out_npz.exists():
        print(f"[skip] {out_npz} already exists")
        return

    sst_list = []
    anom_list = []
    time_list = []
    lat_ref = None
    lon_ref = None

    chunks = date_chunks(START_DATE, END_DATE, step_days=60)

    def _download_chunk(idx_chunk: tuple[int, tuple[dt.date, dt.date]]):
        i, (d0, d1) = idx_chunk
        t0 = f"{d0.isoformat()}T12:00:00Z"
        t1 = f"{d1.isoformat()}T12:00:00Z"
        q = (
            f"sst[({t0}):1:({t1})][(0.0)][({lat_min}):{stride}:({lat_max})][({lon_min}):{stride}:({lon_max})],"
            f"anom[({t0}):1:({t1})][(0.0)][({lat_min}):{stride}:({lat_max})][({lon_min}):{stride}:({lon_max})]"
        )
        url = f"{ERDDAP_BASE}?{q}"
        print(f"[{i}/{len(chunks)}] Downloading {out_npz.name} {d0}..{d1} ...", flush=True)
        with tempfile.NamedTemporaryFile(suffix=".nc", delete=False) as tf:
            tmp_path = tf.name
        try:
            for attempt in range(1, 5):
                try:
                    urllib.request.urlretrieve(url, tmp_path)
                    break
                except (urllib.error.HTTPError, urllib.error.URLError) as exc:
                    if attempt == 4:
                        raise
                    wait_s = 5 * attempt
                    print(f"[{i}/{len(chunks)}] Retry {attempt}/3 after {exc}; sleeping {wait_s}s ...", flush=True)
                    time.sleep(wait_s)
            with netcdf_file(tmp_path, "r", mmap=False) as nc:
                t_sec = nc.variables["time"].data.astype(np.float64)
                lat = nc.variables["latitude"].data.astype(np.float32)
                lon = nc.variables["longitude"].data.astype(np.float32)
                sst_var = nc.variables["sst"]
                anom_var = nc.variables["anom"]
                sst = sst_var.data[:, 0, :, :].astype(np.float32)
                anom = anom_var.data[:, 0, :, :].astype(np.float32)
                # Handle _FillValue / NaN
                fv_s = getattr(sst_var, "_FillValue", np.nan)
                fv_a = getattr(anom_var, "_FillValue", np.nan)
                if not np.isnan(fv_s):
                    sst = np.where(sst == fv_s, np.nan, sst)
                if not np.isnan(fv_a):
                    anom = np.where(anom == fv_a, np.nan, anom)
                print(f"[{i}/{len(chunks)}] Done {out_npz.name} {d0}..{d1} shape={sst.shape}", flush=True)
                return t_sec, lat, lon, sst, anom
        finally:
            if os.path.exists(tmp_path):
                os.unlink(tmp_path)

    with ThreadPoolExecutor(max_workers=2) as pool:
        chunk_results = list(pool.map(_download_chunk, enumerate(chunks, 1)))

    for t_sec, lat, lon, sst, anom in chunk_results:
        if lat_ref is None:
            lat_ref = lat
            lon_ref = lon
        time_list.append(t_sec)
        sst_list.append(sst)
        anom_list.append(anom)

    times = np.concatenate(time_list, axis=0)
    sst_all = np.concatenate(sst_list, axis=0)
    anom_all = np.concatenate(anom_list, axis=0)
    dates = np.array(
        [dt.datetime.fromtimestamp(float(t), tz=dt.timezone.utc).date().isoformat() for t in times]
    )
    out_npz.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        out_npz,
        dates=dates,
        times=times,
        lat=lat_ref,
        lon=lon_ref,
        sst=sst_all,
        anom=anom_all,
    )
    valid = np.isfinite(sst_all)
    print(
        f"[saved] {out_npz} shape={sst_all.shape} valid={valid.mean():.3f} "
        f"sst_range=[{np.nanmin(sst_all):.2f}, {np.nanmax(sst_all):.2f}] °C",
        flush=True,
    )


def fetch_giss_d18o(nc_path: Path) -> None:
    """Download NASA GISS LeGrande & Schmidt (2006) gridded seawater d18O NetCDF if absent."""
    if nc_path.exists():
        print(f"[skip] {nc_path} already exists")
        return
    nc_path.parent.mkdir(parents=True, exist_ok=True)
    print(f"[download] Fetching {GISS_D18O_URL} -> {nc_path} ...", flush=True)
    with tempfile.NamedTemporaryFile(dir=nc_path.parent, suffix=".nc.part", delete=False) as tf:
        tmp_path = Path(tf.name)
    try:
        urllib.request.urlretrieve(GISS_D18O_URL, str(tmp_path))
        os.replace(tmp_path, nc_path)
    finally:
        if tmp_path.exists():
            tmp_path.unlink()
    print(f"[saved] {nc_path} ({nc_path.stat().st_size} bytes)", flush=True)


def parse_giss_d18o(nc_path: Path, out_npz: Path) -> None:
    if out_npz.exists():
        print(f"[skip] {out_npz} already exists")
        return
    with netcdf_file(str(nc_path), "r", mmap=False) as nc:
        print("GISS NetCDF vars:", list(nc.variables.keys()), flush=True)
        lat = nc.variables["lat"].data.astype(np.float32)
        lon = nc.variables["lon"].data.astype(np.float32)
        # Find the d18o variable
        d18o_key = [k for k in nc.variables.keys() if "d18" in k.lower() or "o18" in k.lower()][0]
        var = nc.variables[d18o_key]
        arr = var.data.astype(np.float32)
        if arr.ndim == 3:
            surf = arr[0, :, :]  # surface layer (0 m)
        else:
            surf = arr
        fv = getattr(var, "_FillValue", None)
        if fv is not None:
            surf = np.where(np.isclose(surf, fv) | (np.abs(surf) > 50), np.nan, surf)
        else:
            surf = np.where(np.abs(surf) > 50, np.nan, surf)

        # Normalize lon to [0, 360) if needed
        lon360 = np.where(lon < 0, lon + 360.0, lon)
        order = np.argsort(lon360)
        lon360 = lon360[order]
        surf = surf[:, order]

        lat_mask = (lat >= -45.5) & (lat <= -9.5)
        lon_mask = (lon360 >= 44.5) & (lon360 <= 115.5)
        sio_lat = lat[lat_mask]
        sio_lon = lon360[lon_mask]
        sio_d18o = surf[np.ix_(lat_mask, lon_mask)]

    np.savez_compressed(out_npz, lat=sio_lat, lon=sio_lon, d18o_sw=sio_d18o)
    print(
        f"[saved] {out_npz} shape={sio_d18o.shape} "
        f"d18o_sw range=[{np.nanmin(sio_d18o):.3f}, {np.nanmax(sio_d18o):.3f}] ‰ "
        f"mean={np.nanmean(sio_d18o):.3f} std={np.nanstd(sio_d18o):.3f}",
        flush=True,
    )


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    raw = root / "data" / "raw"
    giss_nc = raw / "giss_calculated_d18O_v1_1.nc"
    fetch_giss_d18o(giss_nc)
    parse_giss_d18o(giss_nc, raw / "giss_d18o_sio.npz")
    fetch_oisst_basin(raw / "oisst_sio_20140308_20150729.npz", -45.0, -10.0, 45.0, 115.0, stride=2)
    fetch_oisst_basin(raw / "oisst_natl_20140308_20150729.npz", 10.0, 45.0, -75.0, -5.0, stride=2)


if __name__ == "__main__":
    main()
