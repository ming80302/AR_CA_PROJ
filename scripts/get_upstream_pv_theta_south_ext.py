#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# Extend get_upstream_pv_theta.py's PV/T/U/V field further south, from its existing
# 15N floor down past the equator, to resolve the 15N censoring found in
# CA_ridging_persistence_trough_latitude_pv.ipynb (its PV-based equatorward-extent
# diagnostic hits the same domain floor the pre-extension Z300 test had, for events
# whose DT-pressure anomaly never relaxes before 15N -- plausibly including March
# 2026 itself, given the Z300 method's own extended-domain reading of 7.8-13.2N for
# its southern-trough branch).
#
# Same 4 variables (PV, T, U, V), same 11-level DT-crossing bracket, same lon domain
# and month window as get_upstream_pv_theta.py -- only the latitude band changes --
# so the output merges cleanly onto the existing field along latitude.
#
# LAT_N=16.0 deliberately overlaps the existing domain's 15N edge by one degree
# (not a hard seam at 15.0), mirroring get_z300_south_ext.py's convention, so the
# merge can be checked for continuity at the overlap before trusting it.
#
# Usage:  python get_upstream_pv_theta_south_ext.py <year>
#
# Output: one NetCDF file per year with PV, T, U, V over the extended southern band,
# to be concatenated with upstream_pv_theta_<year>.nc along latitude.

import os
import sys
import glob
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import xarray as xr

dir_pl = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.pl/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'

# Southern extension band: equator + a few degrees' buffer, up to a 1-degree
# overlap with get_upstream_pv_theta.py's existing 15N floor.
LAT_S, LAT_N = -5.0, 16.0
LON_W, LON_E = 140.0, 250.0   # matches get_upstream_pv_theta.py exactly

# Same DT-crossing level bracket as get_upstream_pv_theta.py.
LEVELS = [500.0, 400.0, 300.0, 250.0, 200.0, 175.0, 150.0, 125.0, 100.0, 70.0, 50.0]
MONTHS = [1, 2, 3, 4]  # matches get_upstream_pv_theta.py


def read_one_pl_day(args):
    flnm, varname = args
    with xr.open_dataset(flnm, engine='netcdf4') as ds:
        da = ds[varname].sel(
            level=LEVELS,
            latitude=slice(LAT_N, LAT_S),
            longitude=slice(LON_W, LON_E),
        ).mean(dim='time').load()
    return da


def extract_pl_var(year, varcode, grid, varname, out_name):
    """Pressure-level analysis field, one file per day, all LEVELS kept -- grid is
    'sc' (scalar, PV/T) or 'uv' (vector, U/V). Returns (DataArray, day_strs), same
    convention as get_upstream_pv_theta.py's check_day_strs_match."""
    day_das, day_strs = [], []
    for month in MONTHS:
        yyyymm = f'{year}{month:02d}'
        pattern = os.path.join(dir_pl, yyyymm, f'e5.oper.an.pl.{varcode}.ll025{grid}.*.nc')
        flnms = sorted(glob.glob(pattern))
        if not flnms:
            print(f'WARNING: no files found for {yyyymm} ({varcode})')
            continue
        tasks = [(f, varname) for f in flnms]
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
    all_days = set().union(*(set(d) for d in named_day_strs.values()))
    for varname, days in named_day_strs.items():
        missing = sorted(all_days - set(days))
        if missing:
            print(f'WARNING: {varname} is missing {len(missing)} day(s) the other '
                  f'variable(s) have: {missing[:5]}{"..." if len(missing) > 5 else ""}')


def main():
    year = int(sys.argv[1])
    flnm_o = os.path.join(dir_o, f'upstream_pv_theta_south_ext_{year}.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    print(f'{year}: extracting PV ...')
    pv, pv_days = extract_pl_var(year, '128_060_pv', 'sc', 'PV', 'pv')
    pv.attrs.update(units='K m**2 kg**-1 s**-1', description='daily-mean potential vorticity')

    print(f'{year}: extracting T ...')
    t, t_days = extract_pl_var(year, '128_130_t', 'sc', 'T', 't')
    t.attrs.update(units='K', description='daily-mean temperature')

    print(f'{year}: extracting U ...')
    u, u_days = extract_pl_var(year, '128_131_u', 'uv', 'U', 'u')
    u.attrs.update(units='m/s', description='daily-mean zonal wind')

    print(f'{year}: extracting V ...')
    v, v_days = extract_pl_var(year, '128_132_v', 'uv', 'V', 'v')
    v.attrs.update(units='m/s', description='daily-mean meridional wind')

    check_day_strs_match({'pv': pv_days, 't': t_days, 'u': u_days, 'v': v_days})
    ds_out = xr.merge([pv, t, u, v])
    ds_out.attrs['script'] = 'get_upstream_pv_theta_south_ext.py'
    ds_out.attrs['box'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (Pacific-North America, extended south)'
    ds_out.attrs['levels_hPa'] = str(LEVELS)
    ds_out.attrs['months'] = 'Jan-Apr'
    ds_out.attrs['purpose'] = ('Southern extension of upstream_pv_theta_<year>.nc, to resolve the '
                                '15N domain-floor censoring in CA_ridging_persistence_trough_latitude_pv.ipynb. '
                                '1-degree overlap (15-16N) with the parent field for continuity checking.')

    print(flnm_o)
    ds_out.to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
