#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# Extract daily-mean 500 hPa and 700 hPa vertical velocity (omega, Pa/s -- positive
# = subsidence) plus 850 hPa temperature over the same California bounding box as
# get_z500_t700_ca.py, for January-April of a single year, from the ERA5
# pressure-level archive.
#
# Motivation: CA_snowmelt_solar_dynamics_sweetspot.ipynb's Section 9k found that an
# SSRD-anomaly ("solar") signal is absorbed by the real Z500/T700 ridge amplitude,
# and narrated this as "ridge-driven subsidence both warms the column and suppresses
# cloud cover" -- but that notebook never loaded any vertical-motion or stability
# field, so the subsidence half of that story was asserted, not checked. This script
# fetches what's needed to check it directly: omega at the two levels already used
# for ridge amplitude (500/700 hPa), and T850 to pair with the existing T700 for a
# simple lower-tropospheric stability index (theta_700 - theta_850).
#
# Usage:  python get_vertical_motion_ca.py <year>
#
# Output: one NetCDF file per year (w500, w700, t850) already averaged onto the
# same small CA box used throughout this project, small enough for the analysis
# notebook to load directly.

import os
import sys
import glob
from concurrent.futures import ProcessPoolExecutor

import pandas as pd
import xarray as xr

dir_era5 = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.pl/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'

# Same California bounding box as get_z500_t700_ca.py
LAT_S, LAT_N = 32.0, 42.5
LON_W, LON_E = 235.0, 246.0   # -125.0 to -114.0 deg E

MONTHS = [1, 2, 3, 4]  # January - April, matching the Z500/T700 record this joins against


def read_one_day(args):
    flnm, varname, level = args
    with xr.open_dataset(flnm) as ds:
        da = ds[varname].sel(
            level=level,
            latitude=slice(LAT_N, LAT_S),
            longitude=slice(LON_W, LON_E),
        ).mean(dim='time').load()
    return da.drop_vars('level')


def extract_var(year, varcode, varname, level, out_level_name):
    """Same pattern as get_z500_t700_ca.py's extract_var -- see that script for the
    day_strs rationale (per-variable RDA archives can have mismatched day coverage)."""
    day_das = []
    day_strs = []
    for month in MONTHS:
        yyyymm = f'{year}{month:02d}'
        pattern = os.path.join(dir_era5, yyyymm, f'e5.oper.an.pl.{varcode}.ll025sc.*.nc')
        flnms = sorted(glob.glob(pattern))
        if not flnms:
            print(f'WARNING: no files found for {yyyymm} ({varcode})')
            continue
        tasks = [(f, varname, level) for f in flnms]
        with ProcessPoolExecutor(max_workers=8) as ex:
            results = list(ex.map(read_one_day, tasks))
        for flnm, da in zip(flnms, results):
            yyyymmdd = os.path.basename(flnm).split('.')[-2].split('_')[0][:8]
            day_das.append(da)
            day_strs.append(yyyymmdd)

    time_index = pd.to_datetime(day_strs, format='%Y%m%d')
    out = xr.concat(day_das, dim='time')
    out = out.assign_coords(time=time_index).sortby('time')
    out = out.rename(out_level_name)
    return out, day_strs


def check_day_strs_match(named_day_strs):
    all_days = set().union(*(set(d) for d in named_day_strs.values()))
    for varname, days in named_day_strs.items():
        missing = sorted(all_days - set(days))
        if missing:
            print(f'WARNING: {varname} is missing {len(missing)} day(s) the other '
                  f'variable(s) have: {missing[:5]}{"..." if len(missing) > 5 else ""}')


def main():
    year = int(sys.argv[1])
    flnm_o = os.path.join(dir_o, f'vertical_motion_ca_{year}.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    print(f'{year}: extracting omega (W) at 500 hPa over CA box ...')
    w500, w500_days = extract_var(year, '128_135_w', 'W', 500.0, 'w500')
    w500.attrs['units'] = 'Pa s**-1'
    w500.attrs['description'] = 'daily-mean 500 hPa vertical velocity (omega; positive = subsidence) over CA box'

    print(f'{year}: extracting omega (W) at 700 hPa over CA box ...')
    w700, w700_days = extract_var(year, '128_135_w', 'W', 700.0, 'w700')
    w700.attrs['units'] = 'Pa s**-1'
    w700.attrs['description'] = 'daily-mean 700 hPa vertical velocity (omega; positive = subsidence) over CA box'

    print(f'{year}: extracting T850 over CA box ...')
    t850, t850_days = extract_var(year, '128_130_t', 'T', 850.0, 't850')
    t850.attrs['units'] = 'K'
    t850.attrs['description'] = 'daily-mean 850 hPa temperature over CA box'

    check_day_strs_match({'w500': w500_days, 'w700': w700_days, 't850': t850_days})
    ds_out = xr.merge([w500, w700, t850])
    ds_out.attrs['script'] = 'get_vertical_motion_ca.py'
    ds_out.attrs['box'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (California)'
    ds_out.attrs['months'] = 'Jan-Apr'
    ds_out.attrs['purpose'] = (
        'Checks the Section 9k "ridge-driven subsidence" narrative in '
        'CA_snowmelt_solar_dynamics_sweetspot.ipynb with real vertical-motion and '
        'stability data, pairs with z500_t700_ca_<year>.nc (same box/years/months).'
    )

    print(flnm_o)
    ds_out.to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
