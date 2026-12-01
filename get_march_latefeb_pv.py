#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# Extract potential vorticity (PV) at the same 11 levels (1000-150 hPa) and
# domain as get_analog_pv.py / get_analog_trajectory_fields.py, for March/Late
# Feb 2026's own window -- the one episode pair this project's PV coverage
# still didn't reach. get_analog_pv.py fixed the vertical-coverage gap (500-50
# hPa dynamic-tropopause-only -> full 1000-150 hPa column) for the five
# historical analogs; this closes the same gap for the two WY2026 cases the
# whole comparison is anchored to, so a PV-erosion generality check can be run
# across all seven episodes on equal footing, not six analogs plus two cases
# still missing the field.
#
# Same window as trajectory_fields_202602-202604.nc (2026-02-20 to 2026-04-02)
# -- not re-derived from the episode onset dates the way get_analog_pv.py's
# per-analog window is, since that file already exists and both March's and
# Late Feb's day-5 seeds/10-day backward integrations fall well inside it with
# margin to spare (no clipping risk the way Late Feb's original fetch had).
#
# PV only (T/U/V/W/Q already covered, hourly, by trajectory_fields_202602-202604.nc).
# Daily-mean, matching get_analog_pv.py's convention (trajectory integration is
# hourly; PV is interpolated onto the trajectory's daily-resolution position).
#
# Usage:  python get_march_latefeb_pv.py
#
# Output: one NetCDF, march_latefeb_pv_202602-202604.nc, daily-mean PV, 11 levels.

import os
import glob
from concurrent.futures import ProcessPoolExecutor

import pandas as pd
import xarray as xr

dir_pl = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.pl/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'

# Same domain as get_analog_pv.py / get_analog_trajectory_fields.py / trajectory_fields_202602-202604.nc.
LAT_S, LAT_N = -5.0, 65.0
LON_W, LON_E = 140.0, 250.0

# Same 11 levels as get_analog_pv.py -- the full column the trajectories traverse, not
# just the 500-50 hPa dynamic-tropopause bracket.
LEVELS = [1000.0, 925.0, 850.0, 700.0, 600.0, 500.0, 400.0, 300.0, 250.0, 200.0, 150.0]

START_DATE = pd.Timestamp('2026-02-20')
END_DATE = pd.Timestamp('2026-04-02')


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
    flnm_o = os.path.join(dir_o, 'march_latefeb_pv_202602-202604.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    print(f'Fetch window {START_DATE.date()} to {END_DATE.date()} '
          f'(matches trajectory_fields_202602-202604.nc exactly)')

    pv, pv_days = extract_pv(START_DATE, END_DATE)
    print(f'pv: {len(pv_days)} day-files, shape {pv.shape}')
    pv.attrs.update(units='K m**2 kg**-1 s**-1', description='daily-mean potential vorticity')

    ds_out = pv.to_dataset()
    ds_out.attrs['script'] = 'get_march_latefeb_pv.py'
    ds_out.attrs['box'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (Pacific-North America, extended south)'
    ds_out.attrs['levels_hPa'] = str(LEVELS)
    ds_out.attrs['date_range'] = f'{START_DATE.date()} to {END_DATE.date()}, daily-mean'
    ds_out.attrs['purpose'] = ('PV along the full tropospheric column (not just the 500-50 hPa '
                                'dynamic-tropopause bracket) for March/Late Feb 2026, to bring '
                                'these two episodes onto the same PV-coverage footing as the five '
                                'historical analogs (get_analog_pv.py) for a 7-episode PV-erosion '
                                'generality check.')

    print(flnm_o)
    ds_out.to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
