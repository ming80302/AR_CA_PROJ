#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# Extract ERA5's own SNOW-WATER-BUDGET fields over the Sierra box, Jan-May of one
# year, for the sublimation-vs-melt partition of rapid SWE loss (CLAUDE.md Sec 5.2:
# "A decline in SWE is not necessarily equivalent to melt alone ... sublimation,
# compaction, rain-on-snow"). The whole H1 chain labels rapid SWE decline "melt";
# ERA5's land-surface model explicitly separates the two sink terms, so it can say
# how much of an ablation episode is melt vs sublimation.
#
#   SMLT (128_045)  snowmelt            (accumu, m w.e.; POSITIVE = water melted)
#   ES   (128_044)  snow evaporation    (accumu, m w.e.; ECMWF sign: NEGATIVE = mass
#                                        sublimated/evaporated UP off the snow)
#   SF   (128_144)  snowfall            (accumu, m w.e.; accumulation, for budget close)
#   SD   (128_141)  snow depth = SWE    (an.sfc, m w.e.; ERA5's own SWE state)
#
# Same Sierra box + de-accumulation (06Z-06Z day, sum of forecast_hour) conventions
# as get_surface_energy_sierra.py / get_ssrd_sierra.py. SD follows get_land_atm_ca's
# an.sfc daily-mean path. Note these are ERA5 LAND-MODEL diagnostics, not observations
# (its snow scheme has known biases) -- used to PARTITION a modeled budget and compare
# against the SNOTEL-observed decline, not as ground truth.
#
# Usage:  python get_snow_budget_sierra.py <year>
# Output: snow_budget_sierra_<year>.nc (daily, Sierra-box mean).

import os
import sys
import glob

import numpy as np
import pandas as pd
import xarray as xr

dir_accumu = '/glade/campaign/collections/rda/data/d633000/e5.oper.fc.sfc.accumu/'
dir_an_sfc = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.sfc/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'

LAT_S, LAT_N = 34.5, 40.0            # Sierra box, byte-identical to get_ssrd_sierra.py
LON_W, LON_E = 239.0, 243.5
MONTHS = [1, 2, 3, 4, 5]

ACCUMU_VARS = [
    ('128_045_smlt', 'SMLT', 'smlt'),   # snowmelt (positive)
    ('128_044_es', 'ES', 'es'),         # snow evaporation/sublimation (negative=loss)
    ('128_144_sf', 'SF', 'sf'),         # snowfall
]


def load_half_day_total(flnm, varname):
    with xr.open_dataset(flnm) as ds:
        return ds[varname].sel(latitude=slice(LAT_N, LAT_S),
                               longitude=slice(LON_W, LON_E)).sum(dim='forecast_hour').load()


def extract_accumu_var(year, varcode, varname, out_name):
    das = []
    for month in MONTHS:
        yyyymm = f'{year}{month:02d}'
        pattern = os.path.join(dir_accumu, yyyymm, f'e5.oper.fc.sfc.accumu.{varcode}.ll025sc.*.nc')
        flnms = sorted(glob.glob(pattern))
        if not flnms:
            print(f'WARNING: no files for {yyyymm} ({varcode})')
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
        if len(idx) == 2:
            day_vals.append(vals[idx].sum())
            day_dates.append(d)
        else:
            print(f'WARNING: {out_name} {d.date()} has {len(idx)} init(s), not 2 -- dropped')
    return xr.DataArray(np.array(day_vals), dims=('time',),
                        coords={'time': pd.to_datetime(day_dates)}, name=out_name).sortby('time')


def extract_an_sfc_var(year, varcode, varname, out_name):
    month_das = []
    for month in MONTHS:
        yyyymm = f'{year}{month:02d}'
        pattern = os.path.join(dir_an_sfc, yyyymm, f'e5.oper.an.sfc.{varcode}.ll025sc.*.nc')
        flnms = sorted(glob.glob(pattern))
        if not flnms:
            print(f'WARNING: no files for {yyyymm} ({varcode})')
            continue
        assert len(flnms) == 1, (yyyymm, varcode, flnms)
        with xr.open_dataset(flnms[0], engine='netcdf4') as ds:
            da = ds[varname].sel(latitude=slice(LAT_N, LAT_S),
                                 longitude=slice(LON_W, LON_E)).load()
        month_das.append(da.resample(time='1D').mean())
    out = xr.concat(month_das, dim='time').sortby('time')
    weights = np.cos(np.deg2rad(out.latitude))
    return out.weighted(weights).mean(dim=('latitude', 'longitude')).rename(out_name)


def main():
    year = int(sys.argv[1])
    flnm_o = os.path.join(dir_o, f'snow_budget_sierra_{year}.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    das = []
    for varcode, varname, out_name in ACCUMU_VARS:
        print(f'{year}: extracting {out_name.upper()} ({varcode}) over Sierra box ...')
        da = extract_accumu_var(year, varcode, varname, out_name)
        da.attrs.update(units='m of water equivalent', varcode=varcode,
                        day_convention='06Z to 06Z(next day), sum of two 12-hour accumulations')
        if out_name == 'es':
            da.attrs['sign'] = 'ECMWF: NEGATIVE = sublimation/evaporation loss off the snow'
        das.append(da)

    print(f'{year}: extracting SD (128_141, ERA5 SWE) over Sierra box ...')
    sd = extract_an_sfc_var(year, '128_141_sd', 'SD', 'sd')
    sd.attrs.update(units='m of water equivalent', varcode='128_141_sd',
                    description='daily-mean snow depth (SWE), ERA5 state, Sierra-box mean')
    das.append(sd)

    ds_out = xr.merge(das)
    ds_out.attrs['script'] = 'get_snow_budget_sierra.py'
    ds_out.attrs['box'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (Sierra, matches get_ssrd_sierra.py)'
    ds_out.attrs['purpose'] = ('ERA5 snow-water budget to partition rapid SWE loss into melt (SMLT) vs '
                               'sublimation (ES); ERA5 land-model diagnostics, not observations')
    print(flnm_o)
    ds_out.to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
