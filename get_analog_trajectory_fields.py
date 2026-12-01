#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# Extract hourly, multi-level U/V/omega(W)/T/Q for the five independent historical
# analog episodes in the pre-registered design for testing whether March 2026's
# diabatic-warming signature (CA_ridging_persistence_march_vs_latefeb_trajectory_ensemble.ipynb:
# +9.75K pooled dtheta vs. Late Feb's +0.31K, p=0.0081) generalizes to other strong
# ridging episodes, or is specific to the one WY2026 comparison pair tested so far.
#
# Same schema as get_trajectory_fields.py (same domain, same 11 levels, same five
# variables) -- reused verbatim, parameterized by episode instead of one fixed
# 2026 date range. One array index per episode (1-5).
#
# Episode selection (pre-registered before running any trajectory): rank all 48
# Z500 events in ca_z500_t700_events_1990-2025_detrended_mindur5.csv by combined
# percentile score (mean of duration-percentile, intensity-percentile), take the
# top-ranked event per decade (1990s/2000s/2010s/2020s) for temporal spread, plus
# one additional same-calendar-month (March) case for a direct seasonal check.
# None of these approach March 2026's own duration (19d) or intensity (2.72 sigma)
# -- the 36-year record's max is 12d/2.29 sigma -- so this is "best available per
# stratum," stated up front, not an exact match.
#
# Per-episode window: [start_date - 7 days, start_date + 5 days]. The ensemble
# design (CA_ridging_persistence_march_vs_latefeb_trajectory_ensemble.ipynb) seeds
# at each episode's own "day 5" (start_date + 5 days) and integrates 10 days
# backward -- that notebook's own caveat found Late Feb's day-5 backward
# integration needed data back to 2 days before its fetch window began (clipped
# trajectories, reported honestly rather than silently extrapolated). The 7-day
# lookback here (vs. the minimum 10 implied by day5 - 10 = start_date - 5) adds a
# 2-day safety margin learned directly from that clipping, not a guess.
#
# Usage:  python get_analog_trajectory_fields.py <array_index 1-5>
#
# Output: one NetCDF per episode, analog_trajectory_fields_<label>.nc, hourly,
# 11 levels, same five variables as get_trajectory_fields.py.

import os
import sys
import glob
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import xarray as xr

dir_pl = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.pl/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'

# Same domain as get_trajectory_fields.py -- already proven wide enough south
# (-5N) to capture a deep-tropical trajectory origin without clipping.
LAT_S, LAT_N = -5.0, 65.0
LON_W, LON_E = 140.0, 250.0

# Same 11 levels as get_trajectory_fields.py -- boundary layer through upper-
# tropospheric ridge outflow, all standard ERA5 pressure levels.
LEVELS = [1000.0, 925.0, 850.0, 700.0, 600.0, 500.0, 400.0, 300.0, 250.0, 200.0, 150.0]

# Pre-registered analog episodes (array index -> (label, start_date)), ranked by
# combined duration+intensity percentile within ca_z500_t700_events_1990-2025_
# detrended_mindur5.csv, one per decade plus one bonus March case. start_date is
# each episode's own Z500 threshold-crossing onset (matches the project's
# existing episode-definition convention).
EPISODES = {
    1: ('19950218', pd.Timestamp('1995-02-18')),  # 1990s: dur=7d, peak=2.23 sigma
    2: ('20090110', pd.Timestamp('2009-01-10')),  # 2000s: dur=11d, peak=1.98 sigma (best overall combined score)
    3: ('20160206', pd.Timestamp('2016-02-06')),  # 2010s: dur=11d, peak=1.93 sigma
    4: ('20200422', pd.Timestamp('2020-04-22')),  # 2020s: dur=8d, peak=1.87 sigma (thin decade, n=7 events)
    5: ('20040314', pd.Timestamp('2004-03-14')),  # bonus: independent-year March case, dur=9d, peak=2.07 sigma
}

VARS = [
    ('128_131_u', 'uv', 'U', 'u', 'm/s', 'hourly zonal wind'),
    ('128_132_v', 'uv', 'V', 'v', 'm/s', 'hourly meridional wind'),
    ('128_135_w', 'sc', 'W', 'w', 'Pa/s', 'hourly vertical velocity (omega)'),
    ('128_130_t', 'sc', 'T', 't', 'K', 'hourly temperature'),
    ('128_133_q', 'sc', 'Q', 'q', 'kg/kg', 'hourly specific humidity'),
]


def read_one_file(args):
    flnm, varname = args
    with xr.open_dataset(flnm, engine='netcdf4') as ds:
        da = ds[varname].sel(
            level=LEVELS,
            latitude=slice(LAT_N, LAT_S),
            longitude=slice(LON_W, LON_E),
        ).load()
    return da


def month_range(start, end):
    months = pd.period_range(start, end, freq='M')
    return [(p.year, p.month) for p in months]


def extract_var(start_date, end_date, varcode, grid, varname, out_name):
    day_das, day_strs = [], []
    for year, month in month_range(start_date, end_date):
        yyyymm = f'{year}{month:02d}'
        pattern = os.path.join(dir_pl, yyyymm, f'e5.oper.an.pl.{varcode}.ll025{grid}.*.nc')
        flnms = sorted(glob.glob(pattern))
        if not flnms:
            print(f'WARNING: no files found for {yyyymm} ({varcode})')
            continue
        kept = []
        for f in flnms:
            yyyymmdd = os.path.basename(f).split('.')[-2].split('_')[0][:8]
            d = pd.Timestamp(yyyymmdd)
            if start_date <= d <= end_date:
                kept.append((f, yyyymmdd))
        if not kept:
            continue
        tasks = [(f, varname) for f, _ in kept]
        with ProcessPoolExecutor(max_workers=8) as ex:
            results = list(ex.map(read_one_file, tasks))
        day_das.extend(results)
        day_strs.extend(d for _, d in kept)

    full = xr.concat(day_das, dim='time').sortby('time')
    full = full.rename(out_name)
    print(f'{out_name}: {len(day_strs)} day-files, shape {full.shape}')
    return full, day_strs


def check_day_strs_match(named_day_strs):
    all_days = set().union(*(set(d) for d in named_day_strs.values()))
    for varname, days in named_day_strs.items():
        missing = sorted(all_days - set(days))
        if missing:
            print(f'WARNING: {varname} is missing {len(missing)} day(s) the other '
                  f'variable(s) have: {missing[:5]}{"..." if len(missing) > 5 else ""}')


def main():
    idx = int(sys.argv[1])
    label, episode_start = EPISODES[idx]
    start_date = episode_start - pd.Timedelta(days=7)
    end_date = episode_start + pd.Timedelta(days=5)

    flnm_o = os.path.join(dir_o, f'analog_trajectory_fields_{label}.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    print(f'Episode {idx}/{len(EPISODES)}: {label} (onset {episode_start.date()}), '
          f'fetch window {start_date.date()} to {end_date.date()}')

    out, out_days = {}, {}
    for varcode, grid, varname, out_name, units, desc in VARS:
        print(f'extracting {out_name} ({desc}) ...')
        da, days = extract_var(start_date, end_date, varcode, grid, varname, out_name)
        da.attrs.update(units=units, description=desc)
        out[out_name] = da
        out_days[out_name] = days

    check_day_strs_match(out_days)
    ds_out = xr.merge(list(out.values()))
    ds_out.attrs['script'] = 'get_analog_trajectory_fields.py'
    ds_out.attrs['episode_label'] = label
    ds_out.attrs['episode_onset'] = str(episode_start.date())
    ds_out.attrs['box'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (Pacific-North America, extended south)'
    ds_out.attrs['levels_hPa'] = str(LEVELS)
    ds_out.attrs['date_range'] = f'{start_date.date()} to {end_date.date()}, hourly'
    ds_out.attrs['purpose'] = ('Kinematic back-trajectory input for an independent historical '
                                'analog episode, testing generality of the diabatic-warming '
                                'signature found for March 2026 vs. Late Feb 2026.')

    print(flnm_o)
    ds_out.to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
