#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# Extract potential vorticity (PV) at the SAME 11 levels as
# get_analog_trajectory_fields.py (1000-150 hPa, boundary layer through upper-
# tropospheric ridge outflow) for the five pre-registered historical analog
# episodes -- not the 500-50 hPa dynamic-tropopause-only bracket
# get_upstream_pv_theta.py uses.
#
# Why a wider level range than the existing PV dataset: interpolating PV along
# the already-computed March/Late Feb back-trajectories this round found that
# 30 of 36 relevant seeds (400/500 hPa arrival levels) spent the majority of
# their 10-day path below 500 hPa -- physically expected, since the
# diabatically-active (WCB-flagged) seeds characteristically originate in the
# boundary layer and ascend into the upper troposphere by arrival, which is
# exactly the segment a 500-50 hPa-only PV field can't see. This fetch exists
# so that gap doesn't repeat for the new analog episodes: PV here covers the
# full column the trajectories actually traverse, not just the dynamic-
# tropopause bracket.
#
# PV only (not T/U/V) -- those are already covered, hourly, by
# get_analog_trajectory_fields.py's own T field; no need to duplicate. Daily-
# mean, matching every other PV/Z-field fetch in this project's convention
# (the trajectory integration itself is hourly; PV is interpolated onto the
# trajectory's daily-resolution position, same approach already used for
# March/Late Feb).
#
# Usage:  python get_analog_pv.py <array_index 1-5>
#
# Output: one NetCDF per episode, analog_pv_<label>.nc, daily-mean PV, 11 levels.

import os
import sys
import glob
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import xarray as xr

dir_pl = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.pl/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'

# Same domain as get_analog_trajectory_fields.py.
LAT_S, LAT_N = -5.0, 65.0
LON_W, LON_E = 140.0, 250.0

# Same 11 levels as get_analog_trajectory_fields.py -- the fix for this round's
# vertical-coverage gap.
LEVELS = [1000.0, 925.0, 850.0, 700.0, 600.0, 500.0, 400.0, 300.0, 250.0, 200.0, 150.0]

# Same episode set and fetch window as get_analog_trajectory_fields.py -- kept
# as a separate, identical copy (not a shared import) so each script stays a
# single-purpose, independently-runnable unit, matching this project's existing
# get_*.py convention (e.g. get_z300_south_ext.py duplicates get_upstream_pacific.py's
# domain constants rather than importing them).
EPISODES = {
    1: ('19950218', pd.Timestamp('1995-02-18')),
    2: ('20090110', pd.Timestamp('2009-01-10')),
    3: ('20160206', pd.Timestamp('2016-02-06')),
    4: ('20200422', pd.Timestamp('2020-04-22')),
    5: ('20040314', pd.Timestamp('2004-03-14')),
}


def read_one_pl_day(args):
    flnm, varname = args
    with xr.open_dataset(flnm, engine='netcdf4') as ds:
        da = ds[varname].sel(
            level=LEVELS,
            latitude=slice(LAT_N, LAT_S),
            longitude=slice(LON_W, LON_E),
        ).mean(dim='time').load()
    return da


def extract_pv(start_date, end_date):
    day_das, day_strs = [], []
    months = pd.period_range(start_date, end_date, freq='M')
    for p in months:
        yyyymm = f'{p.year}{p.month:02d}'
        pattern = os.path.join(dir_pl, yyyymm, 'e5.oper.an.pl.128_060_pv.ll025sc.*.nc')
        flnms = sorted(glob.glob(pattern))
        if not flnms:
            print(f'WARNING: no files found for {yyyymm} (PV)')
            continue
        kept = []
        for f in flnms:
            yyyymmdd = os.path.basename(f).split('.')[-2].split('_')[0][:8]
            d = pd.Timestamp(yyyymmdd)
            if start_date <= d <= end_date:
                kept.append((f, yyyymmdd))
        if not kept:
            continue
        tasks = [(f, 'PV') for f, _ in kept]
        with ProcessPoolExecutor(max_workers=8) as ex:
            results = list(ex.map(read_one_pl_day, tasks))
        for (flnm, yyyymmdd), da in zip(kept, results):
            day_das.append(da)
            day_strs.append(yyyymmdd)

    time_index = pd.to_datetime(day_strs, format='%Y%m%d')
    out = xr.concat(day_das, dim='time').assign_coords(time=time_index).sortby('time')
    return out.rename('pv'), day_strs


def main():
    idx = int(sys.argv[1])
    label, episode_start = EPISODES[idx]
    start_date = episode_start - pd.Timedelta(days=7)
    end_date = episode_start + pd.Timedelta(days=5)

    flnm_o = os.path.join(dir_o, f'analog_pv_{label}.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    print(f'Episode {idx}/{len(EPISODES)}: {label} (onset {episode_start.date()}), '
          f'fetch window {start_date.date()} to {end_date.date()}')

    pv, pv_days = extract_pv(start_date, end_date)
    print(f'pv: {len(pv_days)} day-files, shape {pv.shape}')
    pv.attrs.update(units='K m**2 kg**-1 s**-1', description='daily-mean potential vorticity')

    ds_out = pv.to_dataset()
    ds_out.attrs['script'] = 'get_analog_pv.py'
    ds_out.attrs['episode_label'] = label
    ds_out.attrs['episode_onset'] = str(episode_start.date())
    ds_out.attrs['box'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (Pacific-North America, extended south)'
    ds_out.attrs['levels_hPa'] = str(LEVELS)
    ds_out.attrs['date_range'] = f'{start_date.date()} to {end_date.date()}, daily-mean'
    ds_out.attrs['purpose'] = ('PV along the full tropospheric column (not just the 500-50 hPa '
                                'dynamic-tropopause bracket), to interpolate along '
                                'get_analog_trajectory_fields.py\'s back-trajectory paths without '
                                'the vertical-coverage gap found testing this on March/Late Feb 2026.')

    print(flnm_o)
    ds_out.to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
