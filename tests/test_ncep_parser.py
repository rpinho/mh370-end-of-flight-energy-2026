"""Permanent regression tests for NOAA PSL OPeNDAP ASCII parsing (Bug #1) and cached NCEP data."""

from __future__ import annotations

import pathlib

import numpy as np

from src.fetch_ncep import _parse_opendap_4d_slice
from src.physics import load_ncep_profiles, ncep_profile_at

SAMPLE_OPENDAP_ASCII = """Dataset {
    Grid {
     ARRAY:
        Float32 uwnd[time = 1][level = 2][lat = 2][lon = 3];
     MAPS:
        Float64 time[time = 1];
        Float32 level[level = 2];
        Float32 lat[lat = 2];
        Float32 lon[lon = 3];
    } uwnd;
} Datasets/ncep.reanalysis/pressure/uwnd.2014.nc;
---------------------------------------------
uwnd.uwnd[1][2][2][3]
[0][0][0], -8.099991, -8.399994, -9.799988
[0][0][1], -8.399994, -8.599991, -9.699997
[0][1][0], -9.399994, -9.999985, -11.599991
[0][1][1], -9.599991, -10.299988, -11.599991

uwnd.time[1]
1877472.0
"""


def test_bug1_opendap_ascii_row_prefix_regression():
    """Bug #1 regression: OPeNDAP ASCII rows use [0][lev][lat] after var.var[...] header."""
    parsed = _parse_opendap_4d_slice(SAMPLE_OPENDAP_ASCII, "uwnd", nlev=2, nlat=2, nlon=3)
    assert len(parsed) == 2
    assert len(parsed[0]) == 2
    assert len(parsed[0][0]) == 3
    assert abs(parsed[0][0][0] - (-8.099991)) < 1e-6
    assert abs(parsed[1][1][2] - (-11.599991)) < 1e-6


def test_cached_ncep_20140308_00z_integrity():
    """Verify raw NCEP 2014-03-08 00Z file is intact, finite, and covers SIO 7th arc."""
    ds = load_ncep_profiles(pathlib.Path(__file__).resolve().parent.parent / "data" / "ncep_20140308_00z.json")
    assert ds["time_utc"] == "2014-03-08T00:00:00+00:00"
    assert len(ds["levels_hpa"]) == 11
    assert ds["levels_hpa"][0] == 1000.0 and ds["levels_hpa"][-1] == 150.0
    for var in ("uwnd", "vwnd", "air", "hgt"):
        arr = np.asarray(ds["fields"][var], dtype=float)
        assert arr.shape == (11, 13, 17)
        assert np.all(np.isfinite(arr))
    wp = ncep_profile_at(ds, -34.0, 92.5)
    t_sl, p_sl, rho_sl, a_sl = wp.atmo_at(0.0)
    assert 275.0 < t_sl < 310.0
    assert 95000.0 < p_sl < 105000.0
    assert 1.10 < rho_sl < 1.35
    assert 330.0 < a_sl < 355.0
