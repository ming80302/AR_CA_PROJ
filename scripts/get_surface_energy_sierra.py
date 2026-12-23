#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# Extract the melt-relevant, SSRD-INDEPENDENT surface-energy fields over the
# Sierra box, Jan-May of a single year, for the "radiatively ordinary?"
# cross-check (P3 item 11). Companion to get_ssrd_sierra.py -- SAME Sierra box,
# SAME ERA5-archive conventions -- built so the new fields drop straight into
# CA_snowmelt_2026_event_placement.ipynb's percentile framework alongside SSRD.
#
# WHY this script exists (project CLAUDE.md Section 6: "don't trust ERA5 SSRD
# downward radiative flux"):
#   The March-2026 brief calls the event "radiatively ordinary" on the basis of
#   SSRD alone (episode-mean ~55th pct), while flagging that (a) SSRD is the one
#   surface field project policy says not to lean on, and (b) the melt-relevant
#   longwave and sensible-heat pathway is UNTESTED. This script fetches the fields
#   that close both gaps:
#     TISR  (128_212)  TOA incident solar     -- near-astronomical; depends on
#                                                 date/geometry, essentially immune
#                                                 to the ERA5 cloud-SW retrieval
#                                                 bias. The trustworthy anchor for
#                                                 "is the INCOMING solar seasonal
#                                                 /ordinary in a March window?"
#     SSRDC (228_129)  clear-sky surface SW down -- the clear-sky envelope that
#                                                 reaches the surface absent clouds
#                                                 (no cloud retrieval in it).
#     STRD  (128_175)  surface LW down         -- the melt pathway the brief left
#     STRDC (228_130)  clear-sky surface LW down   untested: a warm/moist column
#                                                 radiates more downward LW to the
#                                                 snow regardless of sunshine.
#     SSHF  (128_146)  surface sensible heat   -- warm-air-advection pathway to the
#     SLHF  (128_147)  surface latent heat        snow (turbulent). ECMWF sign:
#                                                 accumulated, DOWNWARD-positive.
#     TCC   (128_164)  total cloud cover       -- context (an.sfc, daily mean).
#
# All accumu fields use the SAME de-accumulation + 06Z-to-06Z(next day) calendar-
# day convention proven in get_ssrd_sierra.py (each forecast_hour step holds its
# own hour's total, not a running sum; sum all 12 steps of the 06Z init and all 12
# of the 18Z init). TCC follows get_land_atm_ca.py's an.sfc monthly/daily-mean path.
#
# Usage:  python get_surface_energy_sierra.py <year>
# Output: one NetCDF/year: surface_energy_sierra_<year>.nc (daily, Sierra-box mean).

import os
import sys
import glob

import numpy as np
import pandas as pd
import xarray as xr

dir_accumu = '/glade/campaign/collections/rda/data/d633000/e5.oper.fc.sfc.accumu/'
dir_an_sfc = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.sfc/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'

# Sierra sub-box, byte-for-byte identical to get_ssrd_sierra.py / get_t2m_sierra.py.
LAT_S, LAT_N = 34.5, 40.0
LON_W, LON_E = 239.0, 243.5

MONTHS = [1, 2, 3, 4, 5]

# (varcode, in-file varname, out-name) for the accumulated (J/m^2/day) fields.
ACCUMU_VARS = [
    ('128_212_tisr', 'TISR', 'tisr'),
    ('228_129_ssrdc', 'SSRDC', 'ssrdc'),
    ('128_175_strd', 'STRD', 'strd'),
    ('228_130_strdc', 'STRDC', 'strdc'),
    ('128_146_sshf', 'SSHF', 'sshf'),
    ('128_147_slhf', 'SLHF', 'slhf'),
]


def load_half_day_total(flnm, varname):
    """One half-month accumu file's 12-hour totals (sum over forecast_hour; each
    step is its own de-accumulated hourly total -- see get_ssrd_sierra.py)."""
    with xr.open_dataset(flnm) as ds:
        da = ds[varname].sel(
            latitude=slice(LAT_N, LAT_S),
            longitude=slice(LON_W, LON_E),
        ).sum(dim='forecast_hour').load()
    return da


def extract_accumu_var(year, varcode, varname, out_name):
    """Daily-total Sierra-box cosine-weighted mean of an accumulated field, Jan-May,
    06Z-to-06Z(next day) calendar days (both the 06Z and 18Z 12-hour totals summed)."""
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
        if len(idx) == 2:  # keep only calendar days with both the 06Z and 18Z accumulation
            day_vals.append(vals[idx].sum())
            day_dates.append(d)
        else:
            print(f'WARNING: {out_name} {d.date()} has {len(idx)} init(s), not 2 -- dropped')

    return xr.DataArray(np.array(day_vals), dims=('time',),
                        coords={'time': pd.to_datetime(day_dates)}, name=out_name).sortby('time')


def extract_an_sfc_var(year, varcode, varname, out_name):
    """Daily-mean Sierra-box cosine-weighted mean of a surface analysis field,
    Jan-May -- same path as get_land_atm_ca.py's extract_an_sfc_var."""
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
    flnm_o = os.path.join(dir_o, f'surface_energy_sierra_{year}.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    das = []
    for varcode, varname, out_name in ACCUMU_VARS:
        print(f'{year}: extracting {out_name.upper()} ({varcode}) over Sierra box ...')
        da = extract_accumu_var(year, varcode, varname, out_name)
        da.attrs['units'] = 'J m-2'
        da.attrs['varcode'] = varcode
        da.attrs['day_convention'] = '06Z to 06Z(next day), sum of two 12-hour ERA5 forecast accumulations'
        if out_name in ('sshf', 'slhf'):
            da.attrs['sign'] = 'ECMWF downward-positive (energy INTO the surface is positive)'
        das.append(da)

    print(f'{year}: extracting TCC (128_164) over Sierra box ...')
    tcc = extract_an_sfc_var(year, '128_164_tcc', 'TCC', 'tcc')
    tcc.attrs.update(units='0-1 fraction', varcode='128_164_tcc',
                     description='daily-mean total cloud cover, Sierra-box mean')
    das.append(tcc)

    ds_out = xr.merge(das)
    ds_out.attrs['script'] = 'get_surface_energy_sierra.py'
    ds_out.attrs['box'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (Sierra, matches get_ssrd_sierra.py)'
    ds_out.attrs['months'] = 'Jan-May'
    ds_out.attrs['purpose'] = ('SSRD-independent surface-energy cross-check (P3 item 11): TOA/clear-sky '
                               'solar envelope + downward-LW/sensible melt pathway; pairs with ssrd_sierra_*.nc')

    print(flnm_o)
    ds_out.to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
