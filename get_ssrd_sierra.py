#!/usr/bin/env python3
# Ming Ge / Claude, Nov 2026
#
# Extract daily-total surface solar radiation downwards (SSRD, J/m^2), Sierra-box
# cosine-latitude-weighted average, for January-May of a single year, from the
# ERA5 accumulated surface-forecast archive.
#
# [Extended 2026-12] MONTHS grown from Jan-Apr to Jan-May, same reason and same
# non-breaking guarantee as get_t2m_sierra.py's equivalent extension -- see that
# script's header.
#
# Built to test a "solar radiation x dynamics sweet spot" hypothesis for the
# Feb->Mar->Apr decline in the synoptic anomaly needed to trigger Sierra rapid
# snowmelt (CA_snowmelt_intensity_vs_duration_test.ipynb,
# CA_t2m_local_heatwave_vs_snowmelt.ipynb): maybe what changes through the season
# isn't only snowpack cold content (Guo and He 2026's mechanism), but the amount of
# incoming shortwave energy available to convert a given atmospheric anomaly into
# melt. SSRD (downward shortwave, before the surface's own evolving albedo) is used
# rather than net shortwave (SSR) specifically to avoid reverse causality -- once
# melt/aging reduces snow albedo, net shortwave rises as a *consequence* of melt,
# which would make SSR a poor predictor of what triggers it.
#
# Same ERA5 accumulation-stitching convention as get_precip_sf_ca.py: ERA5
# forecast-accumulated fields reset every 12 hours (inits at 06Z/18Z); a calendar
# "day" here is a 06Z-to-06Z(next day) window, forecast_hour=12 of the 06Z init
# (06Z-18Z) plus forecast_hour=12 of the 18Z init (18Z-06Z next day).
#
# Usage:  python get_ssrd_sierra.py <year>
#
# Output: one NetCDF file per year with daily-total SSRD, Sierra-box average.

import os
import sys
import glob

import numpy as np
import pandas as pd
import xarray as xr

dir_era5 = '/glade/campaign/collections/rda/data/d633000/e5.oper.fc.sfc.accumu/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'

# Sierra sub-box, matching get_t2m_sierra.py exactly (same box
# CA_snowmelt_events_detrend_5day.ipynb's station-filtering box uses)
LAT_S, LAT_N = 34.5, 40.0
LON_W, LON_E = 239.0, 243.5

MONTHS = [1, 2, 3, 4, 5]


def load_half_day_total(year, month, varcode, varname):
    """Load the full 12-hour total (sum of all 12 forecast_hour steps) over the
    Sierra box for every forecast_initial_time (06Z and 18Z) in a given year-month.

    IMPORTANT, found while building this script: despite the "accumu" stream name
    and get_precip_sf_ca.py's convention of reading only forecast_hour=12,
    this archive's forecast_hour axis is NOT cumulative-from-init for SSRD -- each
    step holds that specific hour's own (de-accumulated) total, not a running sum.
    Confirmed three ways: (1) a single grid point's hour-by-hour SSRD profile
    across one 12-hour window rises then falls back to exactly 0 by the window's
    end, which a non-decreasing running total cannot do; (2) the file's own
    `maximum_value` attribute (4.68e6 J/m^2, i.e. ~1300 W/m^2 average over 1 hour)
    matches a single clear-sky hour's peak irradiance, not a plausible 12-hour
    total (which would need to be at least 12x larger); (3) LSP (precipitation)
    shows the same rise-then-fall, non-monotonic pattern in the same archive,
    suggesting get_precip_sf_ca.py's existing forecast_hour=12-only convention
    may undercount daily precip/snowfall totals by a similar factor -- flagged
    separately, not fixed here (out of scope for this script).
    """
    pattern = os.path.join(dir_era5, f'{year}{month:02d}', f'e5.oper.fc.sfc.accumu.{varcode}.ll025sc.*.nc')
    flnms = sorted(glob.glob(pattern))
    if not flnms:
        print(f'WARNING: no files found for {year}{month:02d} ({varcode})')
        return None
    das = []
    for f in flnms:
        with xr.open_dataset(f) as ds:
            da = ds[varname].sel(
                latitude=slice(LAT_N, LAT_S),
                longitude=slice(LON_W, LON_E),
            ).sum(dim='forecast_hour').load()
            das.append(da)
    return xr.concat(das, dim='forecast_initial_time').sortby('forecast_initial_time')


def daily_total_box_mean(year, varcode, varname, out_name):
    """Sum the 06Z and 18Z 12-hour totals for each calendar day, across all
    of Jan-Apr for one year, cosine-latitude-weighted box mean. Returns a (time,)
    DataArray in the field's native accumulated units, one value per complete
    calendar day."""
    month_das = [load_half_day_total(year, m, varcode, varname) for m in MONTHS]
    month_das = [d for d in month_das if d is not None]
    da = xr.concat(month_das, dim='forecast_initial_time').sortby('forecast_initial_time')

    weights = np.cos(np.deg2rad(da.latitude))
    da_box = da.weighted(weights).mean(dim=('latitude', 'longitude'))

    times = pd.to_datetime(da_box.forecast_initial_time.values)
    dates = times.normalize()
    vals = da_box.values

    day_vals, day_dates = [], []
    df_dates = pd.Series(dates)
    for d, grp in df_dates.groupby(df_dates):
        idx = grp.index.values
        if len(idx) == 2:  # only keep calendar days with both the 06Z and 18Z accumulation present
            day_vals.append(vals[idx].sum())
            day_dates.append(d)
        else:
            print(f'WARNING: {out_name} {d.date()} has {len(idx)} init(s), not 2 -- dropped')

    out = xr.DataArray(
        np.array(day_vals), dims=('time',),
        coords={'time': pd.to_datetime(day_dates)},
        name=out_name,
    )
    return out.sortby('time')


def main():
    year = int(sys.argv[1])
    flnm_o = os.path.join(dir_o, f'ssrd_sierra_{year}.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    print(f'{year}: extracting SSRD over Sierra box ...')
    ssrd = daily_total_box_mean(year, '128_169_ssrd', 'SSRD', 'ssrd')
    ssrd.attrs['units'] = 'J m-2'
    ssrd.attrs['description'] = ('daily-total surface solar radiation downwards, '
                                 'Sierra-box cosine-weighted average, 06Z-06Z day')
    ssrd.attrs['script'] = 'get_ssrd_sierra.py'
    ssrd.attrs['box'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (Sierra, matches t2m_sierra box)'
    ssrd.attrs['months'] = 'Jan-May'
    ssrd.attrs['day_convention'] = '06Z to 06Z(next day), sum of two 12-hour ERA5 forecast accumulations'

    print(flnm_o)
    ssrd.to_dataset().to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
