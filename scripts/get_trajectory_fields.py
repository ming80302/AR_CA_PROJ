#!/usr/bin/env python3
# Ming Ge / Claude, Nov 2026
#
# Extract hourly, multi-level U/V/omega(W)/T/Q over a wide Pacific domain for a
# single contiguous date range -- the data a genuine kinematic back-trajectory
# needs and that no existing fetch in this project provides (every other
# upstream fetch is daily-mean, single-level or a narrow PV/theta bracket).
#
# Built to test two claims flagged as untested in the mechanism-thread README:
# (1) Davis's "deep tropical air" claim for March 2026 -- does air arriving at
#     the ridge actually trace back to the deep tropics, not just a proxy
#     (equatorward trough reach, DT-theta) for it; and
# (2) diabatic heating/latent-heat release along the Kona-low/warm-conveyor-belt
#     pathway -- tracked here as potential-temperature non-conservation along a
#     parcel's path (dtheta/dt along a trajectory == 0 for dry-adiabatic motion;
#     a sustained increase is a direct, standard sign of latent heating).
#
# Scope: this is a single-episode (March 2026) case study, not a population-level
# test -- a real kinematic trajectory calculation at hourly/multi-level
# resolution over 36 years would be prohibitively expensive, and Davis's own
# back-trajectory analysis (the thing being checked) was itself case-study-only.
#
# Usage:  python get_trajectory_fields.py
# (date range is fixed below -- this is a one-off case-study fetch, not a
# per-year production script like the other get_*.py files in this project)
#
# Output: trajectory_fields_202602-202604.nc, hourly, 11 levels, one file.

import os
import glob
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import xarray as xr

dir_pl = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.pl/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'

# Wide enough south to capture a genuine deep-tropical/Kona-low origin (not cut
# off at the project's usual 15N edge), same lon span as every other upstream
# fetch in this project (140E-250E, Pacific-North America).
LAT_S, LAT_N = -5.0, 65.0
LON_W, LON_E = 140.0, 250.0

# 1000-150 hPa: low-level moisture transport through upper-level ridge outflow.
# All 11 are standard ERA5 pressure levels (no interpolation needed).
LEVELS = [1000.0, 925.0, 850.0, 700.0, 600.0, 500.0, 400.0, 300.0, 250.0, 200.0, 150.0]

# Feb 20 - Apr 2, 2026: >=10 days of lookback for every trajectory seed time
# through March's 19-day episode (Mar 11-29), plus a few days' buffer past the
# episode end.
START_DATE = pd.Timestamp('2026-02-20')
END_DATE = pd.Timestamp('2026-04-02')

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


def extract_var(varcode, grid, varname, out_name):
    day_das, day_strs = [], []
    for year, month in month_range(START_DATE, END_DATE):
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
            if START_DATE <= d <= END_DATE:
                kept.append((f, yyyymmdd))
        if not kept:
            print(f'WARNING: {len(flnms)} file(s) found for {yyyymm} ({varcode}) but none fall '
                  f'within [{START_DATE.date()}, {END_DATE.date()}] -- 0 days kept for this month')
            continue
        tasks = [(f, varname) for f, _ in kept]
        with ProcessPoolExecutor(max_workers=8) as ex:
            results = list(ex.map(read_one_file, tasks))
        day_das.extend(results)
        day_strs.extend(d for _, d in kept)

    full = xr.concat(day_das, dim='time').sortby('time')
    full = full.rename(out_name)
    full.attrs.update(units=full.attrs.get('units', ''))
    print(f'{out_name}: {len(day_strs)} day-files, shape {full.shape}')
    return full, day_strs


def check_day_strs_match(named_day_strs):
    """named_day_strs: dict of varname -> day_strs list, each from a separate
    per-variable RDA file tree (U/V/W/T/Q are stored as entirely separate archives,
    so one can be missing a day the others have, even over this short a date range).
    Without this check, xr.merge's default outer join would silently insert NaN for
    the missing variable on that day instead of flagging it."""
    all_days = set().union(*(set(d) for d in named_day_strs.values()))
    for varname, days in named_day_strs.items():
        missing = sorted(all_days - set(days))
        if missing:
            print(f'WARNING: {varname} is missing {len(missing)} day(s) the other '
                  f'variable(s) have: {missing[:5]}{"..." if len(missing) > 5 else ""}')


def main():
    flnm_o = os.path.join(dir_o, 'trajectory_fields_202602-202604.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    out, out_days = {}, {}
    for varcode, grid, varname, out_name, units, desc in VARS:
        print(f'extracting {out_name} ({desc}) ...')
        da, days = extract_var(varcode, grid, varname, out_name)
        da.attrs.update(units=units, description=desc)
        out[out_name] = da
        out_days[out_name] = days

    check_day_strs_match(out_days)
    ds_out = xr.merge(list(out.values()))
    ds_out.attrs['script'] = 'get_trajectory_fields.py'
    ds_out.attrs['box'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (Pacific-North America, extended south)'
    ds_out.attrs['levels_hPa'] = str(LEVELS)
    ds_out.attrs['date_range'] = f'{START_DATE.date()} to {END_DATE.date()}, hourly'
    ds_out.attrs['purpose'] = ('Kinematic back-trajectory input for testing the deep-tropical-air '
                                'and diabatic-heating/WCB claims for March 2026 specifically.')

    print(flnm_o)
    ds_out.to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
