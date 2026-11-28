#!/usr/bin/env python3
# Ming Ge / Claude, Nov 2026
#
# Extract surface sensible/latent heat flux (SSHF, SLHF) and top-layer soil
# moisture (SWVL1) over the CA ridging/warm-spell box, for a single year,
# Jan-Apr -- built to test a *within-episode* land-atmosphere feedback
# hypothesis: does a ridging episode's own surface drying (less evaporative
# cooling, more sensible heating) progressively reinforce its own persistence,
# as opposed to the already-tested-and-contradicted *inter-episode* priming
# version (`CA_ridging_persistence_antecedent_snowpack.ipynb`, which found the
# opposite-signed relationship using Sierra SWE rather than direct surface
# flux/soil-moisture fields over this project's actual CA box).
#
# Same CA box as get_z500_t700_ca.py (32-42.5N, 235-246E) -- these feedback
# metrics need to live in the exact box where persistence is measured, not the
# Sierra snow-network box used elsewhere in this project.
#
# ECMWF sign convention, stated explicitly since it's easy to get backwards:
# SSHF/SLHF are accumulated *downward-positive* fluxes -- daytime sensible/
# latent heat loss from a warming, drying land surface into the atmosphere
# shows up as *increasingly negative* values, not increasingly positive ones.
#
# SSHF/SLHF: ERA5 accumulated surface-forecast archive, same de-accumulation-
# stitching convention as get_ssrd_sierra.py (each forecast_hour step holds its
# own hour's total, not a running sum -- confirmed there, reused here, not
# re-derived). SWVL1: ERA5 surface analysis archive, same monthly-file /
# hourly-to-daily-mean convention as get_upstream_pacific.py's surface fields.
#
# Usage:  python get_land_atm_ca.py <year>
#
# Output: one NetCDF file per year with daily SSHF, SLHF (J/m^2, accumulated
# per calendar day) and SWVL1 (m^3/m^3, daily mean), CA-box cosine-weighted
# average.

import os
import sys
import glob

import numpy as np
import pandas as pd
import xarray as xr

dir_accumu = '/glade/campaign/collections/rda/data/d633000/e5.oper.fc.sfc.accumu/'
dir_an_sfc = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.sfc/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'

# Same CA box as get_z500_t700_ca.py -- the box persistence is actually measured in.
LAT_S, LAT_N = 32.0, 42.5
LON_W, LON_E = 235.0, 246.0   # -125.0 to -114.0 deg E

MONTHS = [1, 2, 3, 4]


def load_half_day_total(flnm, varname):
    """One half-month accumu file's 12-hour totals (sum over forecast_hour, not a
    running-sum read at hour 12 -- see get_ssrd_sierra.py's docstring for why)."""
    with xr.open_dataset(flnm) as ds:
        da = ds[varname].sel(
            latitude=slice(LAT_N, LAT_S),
            longitude=slice(LON_W, LON_E),
        ).sum(dim='forecast_hour').load()
    return da


def extract_accumu_var(year, varcode, varname, out_name):
    """Daily-total CA-box cosine-weighted mean of an accumulated flux field,
    Jan-Apr. Same 06Z-to-06Z(next day) calendar-day convention as get_ssrd_sierra.py."""
    das = []
    for month in MONTHS:
        yyyymm = f'{year}{month:02d}'
        pattern = os.path.join(dir_accumu, yyyymm, f'e5.oper.fc.sfc.accumu.{varcode}.ll025sc.*.nc')
        flnms = sorted(glob.glob(pattern))
        if not flnms:
            print(f'WARNING: no files found for {yyyymm} ({varcode})')
            continue
        for f in flnms:
            das.append(load_half_day_total(f, varname))
    da = xr.concat(das, dim='forecast_initial_time').sortby('forecast_initial_time')

    weights = np.cos(np.deg2rad(da.latitude))
    da_box = da.weighted(weights).mean(dim=('latitude', 'longitude'))

    times = pd.to_datetime(da_box.forecast_initial_time.values)
    dates = times.normalize()
    vals = da_box.values

    day_vals, day_dates = [], []
    df_dates = pd.Series(dates)
    for d, grp in df_dates.groupby(df_dates):
        idx = grp.index.values
        if len(idx) == 2:   # keep only calendar days with both the 06Z and 18Z accumulation
            day_vals.append(vals[idx].sum())
            day_dates.append(d)
        else:
            print(f'WARNING: {out_name} {d.date()} has {len(idx)} init(s), not 2 -- dropped')

    return xr.DataArray(np.array(day_vals), dims=('time',),
                         coords={'time': pd.to_datetime(day_dates)}, name=out_name).sortby('time')


def extract_an_sfc_var(year, varcode, varname, out_name):
    """Daily-mean CA-box cosine-weighted mean of a surface analysis field, Jan-Apr
    -- same pattern as get_upstream_pacific.py's extract_monthly_var. NaN over
    ocean grid cells (box straddles the coast) handled by skipna (default)."""
    month_das = []
    for month in MONTHS:
        yyyymm = f'{year}{month:02d}'
        pattern = os.path.join(dir_an_sfc, yyyymm, f'e5.oper.an.sfc.{varcode}.ll025sc.*.nc')
        flnms = sorted(glob.glob(pattern))
        if not flnms:
            print(f'WARNING: no files found for {yyyymm} ({varcode})')
            continue
        assert len(flnms) == 1, (
            f'expected exactly one monthly file for {yyyymm} ({varcode}), found {len(flnms)}: {flnms}'
        )
        with xr.open_dataset(flnms[0], engine='netcdf4') as ds:
            da = ds[varname].sel(
                latitude=slice(LAT_N, LAT_S),
                longitude=slice(LON_W, LON_E),
            ).load()
        month_das.append(da.resample(time='1D').mean())
    out = xr.concat(month_das, dim='time').sortby('time')
    weights = np.cos(np.deg2rad(out.latitude))
    return out.weighted(weights).mean(dim=('latitude', 'longitude')).rename(out_name)


def main():
    year = int(sys.argv[1])
    flnm_o = os.path.join(dir_o, f'land_atm_ca_{year}.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    print(f'{year}: extracting SSHF over the CA box ...')
    sshf = extract_accumu_var(year, '128_146_sshf', 'SSHF', 'sshf')
    sshf.attrs.update(units='J m-2', description='daily-total sensible heat flux, CA-box mean '
                       '(ECMWF convention: downward-positive; daytime land heating is negative)')

    print(f'{year}: extracting SLHF over the CA box ...')
    slhf = extract_accumu_var(year, '128_147_slhf', 'SLHF', 'slhf')
    slhf.attrs.update(units='J m-2', description='daily-total latent heat flux, CA-box mean '
                       '(ECMWF convention: downward-positive; daytime evaporation is negative)')

    print(f'{year}: extracting SWVL1 over the CA box ...')
    swvl1 = extract_an_sfc_var(year, '128_039_swvl1', 'SWVL1', 'swvl1')
    swvl1.attrs.update(units='m3 m-3', description='daily-mean top-layer (0-7cm) volumetric soil '
                        'water content, CA-box mean')

    ds_out = xr.merge([sshf, slhf, swvl1])
    ds_out.attrs['script'] = 'get_land_atm_ca.py'
    ds_out.attrs['box'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (California, matches get_z500_t700_ca.py)'
    ds_out.attrs['months'] = 'Jan-Apr'

    print(flnm_o)
    ds_out.to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
