#!/usr/bin/env python
"""
H2 item 2 -- fetch JRA-3Q trajectory input fields for the independent-reanalysis
cross-check (reanalysis_crosscheck_ranking.py). Produces one file per episode in the
EXACT schema the ERA5 integrator expects (variables u,v,w,t,q on the 11 FETCH_LEVELS,
in that level ORDER, dims time/level/latitude/longitude), so the validated
population_trajectory_ensemble integrator runs on it unchanged.

WHY JRA-3Q. The one error that does NOT cancel in the cross-episode dtheta ranking is
regime-dependent ERA5 omega bias in March's deep tropical convection. JRA-3Q is an
INDEPENDENTLY PRODUCED reanalysis (different model, different convective scheme,
different assimilation) with its own omega -- so reproducing March's rank-1 on JRA-3Q
omega is the decisive test. (anl_p125 = 1.25deg lat-lon pressure-level analysis,
6-hourly. Coarser than ERA5 hourly/0.25deg -- a real caveat, flagged below -- but that
is the price of independence, and a smoother omega would if anything UNDER-state
March's extremity, making a surviving rank-1 the stronger result.)

SOURCE (on glade, no download):
  /glade/campaign/collections/rda/data/d640000/anl_p125/<YYYYMM>/
  jra3q.anl_p125.<code>.<var>-pres-an-ll125.<YYYYMM>0100_<YYYYMM><dd>18.nc
  one file per variable per month; vvel is Pa/s; levels in hPa; lat 90->-90; lon 0->360.

VARIABLE MAP (JRA-3Q -> ERA5-schema name):
  0_2_2 ugrd -> u   0_2_3 vgrd -> v   0_2_8 vvel -> w (Pa/s)
  0_0_0 tmp  -> t   0_1_0 spfh -> q (kg/kg)

Usage (PBS array over 1..48 historical ridging episodes, + 0 for March, -1 for Late Feb):
  python get_jra3q_trajectory_fields.py <array_index>
  python get_jra3q_trajectory_fields.py 0     # March 2026
  python get_jra3q_trajectory_fields.py -1    # Late Feb 2026
Writes jra3q_trajectory_fields_<case>.nc and appends a manifest row to
jra3q_manifest.csv (case_label, seed_time, field_file) for the cross-check driver.

CAVEATS to carry into any conclusion:
  - 6-hourly vs ERA5 hourly, 1.25deg vs 0.25deg: coarser omega. Compare the RANKING,
    not absolute dtheta (absolute values are not commensurable across resolutions).
  - seed_time MUST match the ERA5 population run's per-episode convention (onset + 5 d,
    the project's "day5"); that is what this script writes. Confirm against the ERA5
    run before trusting the merge in reanalysis_crosscheck_ranking.py.
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

JRA_DIR = Path('/glade/campaign/collections/rda/data/d640000/anl_p125')
DATA_OUT = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
CATALOG = DATA_OUT / 'ca_z500_t700_events_1990-2025_detrended_mindur5.csv'
MANIFEST = Path(__file__).resolve().parent.parent / 'research_review' / 'jra3q_manifest.csv'

# Must match get_population_trajectory_fields.py EXACTLY (domain, levels, window).
LAT_S, LAT_N = -5.0, 65.0
LON_W, LON_E = 140.0, 250.0
FETCH_LEVELS = [1000.0, 925.0, 850.0, 700.0, 600.0, 500.0, 400.0, 300.0, 250.0, 200.0, 150.0]
WIN_BEFORE, WIN_AFTER = 7, 5       # window [onset-7, onset+5]; seed at onset+5 (day5)

VARMAP = {  # ERA5-name -> (code, jra_var_stub)
    'u': ('0_2_2', 'ugrd'),
    'v': ('0_2_3', 'vgrd'),
    'w': ('0_2_8', 'vvel'),
    't': ('0_0_0', 'tmp'),
    'q': ('0_1_0', 'spfh'),
}

# Hardcoded WY2026 cases (onsets match the project convention used elsewhere).
# 0/-1 for manual runs; 49/50 are PBS-array-friendly aliases so one array 1-50 covers
# all 48 historical ridging episodes plus March and Late Feb.
SPECIAL = {
    0:  dict(label='march_day5',   onset='2026-03-11', duration=19.0, peak=2.72),
    49: dict(label='march_day5',   onset='2026-03-11', duration=19.0, peak=2.72),
    -1: dict(label='latefeb_day5', onset='2026-02-20', duration=5.0,  peak=1.50),
    50: dict(label='latefeb_day5', onset='2026-02-20', duration=5.0,  peak=1.50),
}


def monthly_files(var_stub, code, months):
    """All anl_p125 file paths for a variable across the given YYYYMM month strings."""
    out = []
    for ym in months:
        d = JRA_DIR / ym
        hits = sorted(d.glob(f'jra3q.anl_p125.{code}.{var_stub}-pres-an-ll125.{ym}*.nc'))
        if not hits:
            raise FileNotFoundError(f'no JRA-3Q {var_stub} file in {d}')
        out.extend(hits)
    return out


def months_spanned(start, end):
    m = pd.period_range(start.to_period('M'), end.to_period('M'), freq='M')
    return [p.strftime('%Y%m') for p in m]


def fetch_variable(name, start, end):
    code, stub = VARMAP[name]
    files = monthly_files(stub, code, months_spanned(start, end))
    ds = xr.open_mfdataset(files, combine='by_coords', engine='netcdf4')
    var = f'{stub}-pres-an-ll125'
    da = ds[var]
    da = da.sel(pressure_level=FETCH_LEVELS)          # preserves the FETCH order (critical)
    da = da.sel(lat=slice(LAT_N, LAT_S), lon=slice(LON_W, LON_E))  # lat descending in JRA
    da = da.sel(time=slice(start, end))
    da = da.rename({'pressure_level': 'level', 'lat': 'latitude', 'lon': 'longitude'})
    return da.rename(name)


def build_episode(label, onset, duration, peak):
    onset = pd.Timestamp(onset)
    start = onset - pd.Timedelta(days=WIN_BEFORE)
    end = onset + pd.Timedelta(days=WIN_AFTER)
    seed_time = onset + pd.Timedelta(days=WIN_AFTER)   # day5
    print(f'{label}: onset {onset.date()}, window {start.date()}..{end.date()}, seed {seed_time.date()}',
          flush=True)
    das = {name: fetch_variable(name, start, end) for name in VARMAP}
    ds_out = xr.merge([das[n] for n in ['u', 'v', 'w', 't', 'q']])
    assert ds_out.sizes['level'] == len(FETCH_LEVELS), ds_out.sizes
    ds_out.attrs.update(
        script='get_jra3q_trajectory_fields.py', source='JRA-3Q anl_p125 (1.25deg, 6-hourly)',
        episode_label=label, episode_onset=str(onset.date()),
        episode_duration_days=float(duration), episode_peak_sanom=float(peak),
        box=f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E}', levels_hPa=str(FETCH_LEVELS),
        date_range=f'{start.date()} to {end.date()}, 6-hourly',
        purpose='Independent-reanalysis cross-check of the ERA5 400-hPa dtheta ranking (H2 item 2).',
    )
    flnm = DATA_OUT / f'jra3q_trajectory_fields_{label}.nc'
    ds_out.to_netcdf(flnm)
    print(f'  wrote {flnm} ({ds_out.sizes})', flush=True)
    return str(flnm), str(seed_time.date())


def append_manifest(label, seed_time, field_file):
    row = pd.DataFrame([dict(case_label=label, seed_time=seed_time, field_file=field_file, n_per_side=5)])
    if MANIFEST.exists():
        prev = pd.read_csv(MANIFEST)
        prev = prev[prev.case_label != label]
        row = pd.concat([prev, row], ignore_index=True)
    MANIFEST.parent.mkdir(exist_ok=True)
    row.to_csv(MANIFEST, index=False)
    print(f'  manifest -> {MANIFEST}', flush=True)


def main():
    if len(sys.argv) != 2:
        sys.exit('usage: python get_jra3q_trajectory_fields.py <array_index>  '
                 '(0=March, -1=LateFeb, 1..48=historical ridging episode)')
    idx = int(sys.argv[1])
    if idx in SPECIAL:
        c = SPECIAL[idx]
        label, onset, dur, peak = c['label'], c['onset'], c['duration'], c['peak']
    else:
        cat = pd.read_csv(CATALOG)
        rid = cat[cat.variable == '500 hPa height (ridging)'].reset_index(drop=True)
        if not (1 <= idx <= len(rid)):
            sys.exit(f'index {idx} out of range 1..{len(rid)}')
        row = rid.iloc[idx - 1]
        onset = row['start_date']
        label = pd.Timestamp(onset).strftime('%Y%m%d')   # matches ERA5 summary case labels
        dur, peak = float(row['duration_days']), float(row['peak_sanom'])
    field_file, seed_time = build_episode(label, onset, dur, peak)
    append_manifest(label, seed_time, field_file)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
