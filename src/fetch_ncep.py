"""Fetch raw NCEP/NCAR Reanalysis 1 atmospheric profiles for 2014-03-08 00:00 UTC.

Source: NOAA Physical Sciences Laboratory (PSL) OPeNDAP server
https://psl.noaa.gov/thredds/dodsC/Datasets/ncep.reanalysis/pressure/
Variables: uwnd (m/s), vwnd (m/s), air (K), hgt (m)
Domain: lat [-15, -45] deg, lon [75, 115] deg, levels 1000..150 hPa.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import pathlib
import urllib.request

BASE_URL = "https://psl.noaa.gov/thredds/dodsC/Datasets/ncep.reanalysis/pressure"

# 2014 is non-leap: Jan=31, Feb=28 -> Mar 8 is day index 66 (0-based), 00Z = 66*4 = 264
TIME_IDX = 264
LEV_START, LEV_END = 0, 10   # 1000..150 hPa (11 levels)
LAT_START, LAT_END = 42, 54  # -15.0..-45.0 deg (13 lats)
LON_START, LON_END = 30, 46  # 75.0..115.0 deg (17 lons)


def _fetch_text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "mh370-clean-room-physics/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        return resp.read().decode("utf-8")


def _parse_opendap_4d_slice(text: str, varname: str, nlev: int, nlat: int, nlon: int) -> list[list[list[float]]]:
    """Parse OPeNDAP ASCII response for a [1][nlev][nlat][nlon] grid slice."""
    data = [[[0.0 for _ in range(nlon)] for _ in range(nlat)] for _ in range(nlev)]
    header_prefix = f"{varname}.{varname}["
    in_block = False
    count = 0
    for line in text.splitlines():
        s = line.strip()
        if s.startswith(header_prefix):
            in_block = True
            continue
        if in_block:
            if not s:
                break
            if s.startswith("[0]["):
                head, rest = s.split(",", 1)
                parts = head.split("[")
                lev_i = int(parts[2].rstrip("]"))
                lat_i = int(parts[3].rstrip("]"))
                vals = [float(x.strip()) for x in rest.split(",")]
                if len(vals) != nlon:
                    raise ValueError(f"Expected {nlon} lon values, got {len(vals)}")
                data[lev_i][lat_i] = vals
                count += 1
    expected = nlev * nlat
    if count != expected:
        raise ValueError(f"Expected {expected} rows for {varname}, parsed {count}")
    return data


def _verify_time(var: str = "uwnd") -> tuple[float, str]:
    url = f"{BASE_URL}/{var}.2014.nc.ascii?time[{TIME_IDX}:{TIME_IDX}]"
    txt = _fetch_text(url)
    lines = [ln.strip() for ln in txt.splitlines() if ln.strip()]
    hours_since_1800 = float(lines[-1])
    # NCEP Reanalysis 1 time unit: hours since 1800-01-01 00:00:0.0
    epoch = dt.datetime(1800, 1, 1, 0, 0, tzinfo=dt.timezone.utc)
    stamp = epoch + dt.timedelta(hours=hours_since_1800)
    return hours_since_1800, stamp.isoformat()


def fetch_all(out_path: pathlib.Path) -> dict:
    hours, iso_time = _verify_time("uwnd")
    if iso_time != "2014-03-08T00:00:00+00:00":
        raise RuntimeError(f"Time mismatch: got {iso_time}, expected 2014-03-08T00:00:00+00:00")

    levels = [1000.0, 925.0, 850.0, 700.0, 600.0, 500.0, 400.0, 300.0, 250.0, 200.0, 150.0]
    lats = [90.0 - 2.5 * i for i in range(LAT_START, LAT_END + 1)]
    lons = [2.5 * j for j in range(LON_START, LON_END + 1)]

    nlev, nlat, nlon = len(levels), len(lats), len(lons)
    fields = {}
    urls = {}
    for var in ("uwnd", "vwnd", "air", "hgt"):
        url = (
            f"{BASE_URL}/{var}.2014.nc.ascii?"
            f"{var}[{TIME_IDX}:{TIME_IDX}][{LEV_START}:{LEV_END}]"
            f"[{LAT_START}:{LAT_END}][{LON_START}:{LON_END}]"
        )
        txt = _fetch_text(url)
        fields[var] = _parse_opendap_4d_slice(txt, var, nlev, nlat, nlon)
        urls[var] = url

    payload = {
        "source": "NOAA PSL NCEP/NCAR Reanalysis 1 (4x Daily Pressure Levels)",
        "time_utc": iso_time,
        "time_hours_since_1800": hours,
        "levels_hpa": levels,
        "lats_deg": lats,
        "lons_deg": lons,
        "urls": urls,
        "units": {
            "uwnd": "m/s (zonal, eastward positive)",
            "vwnd": "m/s (meridional, northward positive)",
            "air": "K",
            "hgt": "m (geopotential height)",
        },
        "fields": fields,
    }
    raw_bytes = json.dumps(payload, indent=2).encode("utf-8")
    payload["sha256_of_payload"] = hashlib.sha256(raw_bytes).hexdigest()

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    dest = pathlib.Path(__file__).resolve().parent.parent / "data" / "ncep_20140308_00z.json"
    res = fetch_all(dest)
    print(f"Saved NCEP data for {res['time_utc']} to {dest} (sha256={res['sha256_of_payload'][:16]}...)")
