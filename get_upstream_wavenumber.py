#!/usr/bin/env python3
# Ming Ge / Claude, Nov 2026
#
# Full-record upstream fetch for a genuine zonal wavenumber-6-to-8
# decomposition (CA_ridging_persistence_quasi_resonance.ipynb's QRA test).
# get_upstream_pacific.py's 140-250E domain is explicitly flagged there as a
# regional proxy (~30% of a latitude circle) -- this fetches the full
# longitude circle instead, for the same latitude band, but only the 3
# fields a wavenumber/jet-core test actually needs (Z300, U300, V300; no
# MSL/SST/TCC/IVT, which are irrelevant to this question).
#
# Production version of get_upstream_wavenumber_test.py, which only ever
# fetched one size-check year (2026, 416.8 MB -- confirming the ~15 GB
# full-36-year estimate in README's "Mechanism" section to within 5%).
#
# Usage:  python get_upstream_wavenumber.py <year>
# Driven for the full record by job_array_get_upstream_wavenumber.pbs
# (1990-2025, one year per array index); 2026 should be run once separately
# (see that script's header) since it predates the array.
#
# Output: one NetCDF file per year with Z300/U300/V300 on a common daily
# time axis, over the full-circle domain below.

import os
import sys
import glob
from concurrent.futures import ProcessPoolExecutor

import pandas as pd
import xarray as xr

G = 9.80665  # m/s^2, geopotential -> geopotential height

dir_pl = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.pl/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'

# Same latitude band as get_upstream_pacific.py, full longitude circle
# instead of the 140-250E regional proxy.
LAT_S, LAT_N = 15.0, 65.0
LON_W, LON_E = 0.0, 360.0

MONTHS = [1, 2, 3, 4]  # January - April, matches get_upstream_pacific.py


def read_one_pl_day(args):
    flnm, varname, level = args
    with xr.open_dataset(flnm, engine='netcdf4') as ds:
        da = ds[varname].sel(
            level=level,
            latitude=slice(LAT_N, LAT_S),
            longitude=slice(LON_W, LON_E),
        ).mean(dim='time').load()
    return da.drop_vars('level')


def extract_pl_var(year, varcode, grid, varname, level, out_name):
    day_das, day_strs = [], []
    for month in MONTHS:
        yyyymm = f'{year}{month:02d}'
        pattern = os.path.join(dir_pl, yyyymm, f'e5.oper.an.pl.{varcode}.ll025{grid}.*.nc')
        flnms = sorted(glob.glob(pattern))
        if not flnms:
            print(f'WARNING: no files found for {yyyymm} ({varcode})')
            continue
        tasks = [(f, varname, level) for f in flnms]
        with ProcessPoolExecutor(max_workers=8) as ex:
            results = list(ex.map(read_one_pl_day, tasks))
        for flnm, da in zip(flnms, results):
            yyyymmdd = os.path.basename(flnm).split('.')[-2].split('_')[0][:8]
            day_das.append(da)
            day_strs.append(yyyymmdd)

    time_index = pd.to_datetime(day_strs, format='%Y%m%d')
    out = xr.concat(day_das, dim='time').assign_coords(time=time_index).sortby('time')
    return out.rename(out_name), day_strs


def check_day_strs_match(named_day_strs):
    """named_day_strs: dict of varname -> day_strs list, each from a separate
    per-variable RDA file tree (Z/U/V are stored as entirely separate archives,
    so one can be missing a day the others have -- a real possibility across a
    36-year pull, e.g. a partial outage or late-arriving reprocessed day). Without
    this check, xr.merge's default outer join would silently insert NaN for the
    missing variable on that day instead of flagging it."""
    all_days = set().union(*(set(d) for d in named_day_strs.values()))
    for varname, days in named_day_strs.items():
        missing = sorted(all_days - set(days))
        if missing:
            print(f'WARNING: {varname} is missing {len(missing)} day(s) the other '
                  f'variable(s) have: {missing[:5]}{"..." if len(missing) > 5 else ""}')


def main():
    year = int(sys.argv[1])
    flnm_o = os.path.join(dir_o, f'upstream_wavenumber_{year}.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    print(f'{year}: extracting Z300 over the full-longitude-circle domain ...')
    z300, z300_days = extract_pl_var(year, '128_129_z', 'sc', 'Z', 300.0, 'z300')
    z300 = z300 / G
    z300.attrs.update(units='m', description='daily-mean 300 hPa geopotential height')

    print(f'{year}: extracting U300/V300 ...')
    u300, u300_days = extract_pl_var(year, '128_131_u', 'uv', 'U', 300.0, 'u300')
    u300.attrs.update(units='m/s', description='daily-mean 300 hPa zonal wind')
    v300, v300_days = extract_pl_var(year, '128_132_v', 'uv', 'V', 300.0, 'v300')
    v300.attrs.update(units='m/s', description='daily-mean 300 hPa meridional wind')

    check_day_strs_match({'z300': z300_days, 'u300': u300_days, 'v300': v300_days})
    ds_out = xr.merge([z300, u300, v300])
    ds_out.attrs['script'] = 'get_upstream_wavenumber.py'
    ds_out.attrs['box'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (full-circle, for wavenumber decomposition)'
    ds_out.attrs['months'] = 'Jan-Apr'

    print(flnm_o)
    ds_out.to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
