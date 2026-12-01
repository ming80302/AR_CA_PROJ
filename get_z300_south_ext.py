#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# Extend get_upstream_pacific.py's Z300 field further south, from its existing
# 15N floor down past the equator, to resolve the 15N censoring found in
# CA_ridging_persistence_trough_latitude.ipynb (20 of 95 events, 21%, have a
# trough anomaly that never turns positive before the domain's southern edge --
# their true equatorward extent is unmeasurably far south with the existing data).
#
# Z300 only (not U300/V300/MSL/SST/TCC/IVT) -- the trough_latitude notebook
# never uses those fields, and a single pressure-level variable is a fraction
# of get_upstream_pacific.py's cost. Same lon domain and month window as that
# script, so this merges cleanly onto the existing field along latitude.
#
# LAT_N=16.0 deliberately overlaps the existing domain's 15N edge by one degree
# (not a hard seam at 15.0) so the merge can be checked for continuity at the
# overlap before trusting it.
#
# Usage:  python get_z300_south_ext.py <year>
#
# Output: one NetCDF file per year with z300 over the extended southern band,
# to be concatenated with upstream_pacific_<year>.nc's z300 along latitude.

import os
import sys
import glob
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import xarray as xr

G = 9.80665  # m/s^2, geopotential -> geopotential height

dir_pl = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.pl/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'

# Southern extension band: equator + a few degrees' buffer, up to a 1-degree
# overlap with get_upstream_pacific.py's existing 15N floor.
LAT_S, LAT_N = -5.0, 16.0
LON_W, LON_E = 140.0, 250.0   # matches get_upstream_pacific.py exactly

MONTHS = [1, 2, 3, 4]  # matches get_upstream_pacific.py -- trough_latitude.ipynb only uses Jan-Apr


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


def main():
    year = int(sys.argv[1])
    flnm_o = os.path.join(dir_o, f'z300_south_ext_{year}.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    print(f'{year}: extracting Z300 over the southern-extension band ({LAT_S}-{LAT_N}N) ...')
    z300, z300_days = extract_pl_var(year, '128_129_z', 'sc', 'Z', 300.0, 'z300')
    z300 = z300 / G
    z300.attrs.update(units='m', description='daily-mean 300 hPa geopotential height')

    ds_out = z300.to_dataset()
    ds_out.attrs['script'] = 'get_z300_south_ext.py'
    ds_out.attrs['box'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (southern extension of get_upstream_pacific.py)'
    ds_out.attrs['months'] = 'Jan-Apr'
    ds_out.attrs['note'] = ('1-degree overlap with upstream_pacific_<year>.nc at 15-16N, '
                             'for continuity checking before merge')

    print(flnm_o)
    ds_out.to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
