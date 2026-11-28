#!/usr/bin/env python3
# Ming Ge / Claude, Nov 2026
#
# Extract polar-vortex/stratosphere-troposphere-coupling indices -- daily
# zonal-mean 60N zonal wind and 60-90N polar-cap geopotential height, at 10
# hPa and 50 hPa -- for one "label year" Y, spanning Dec 1 of year Y-1 through
# Apr 30 of year Y (not just Jan-Apr of Y like this project's other fetches),
# so a precursor/lag test has weeks of pre-January lead time to work with.
#
# Built to test whether an unusual stratospheric polar-vortex state (a weak
# vortex / warm polar cap, the classic sudden-stratospheric-warming signature)
# precedes and helps explain California ridging persistence -- a dimension
# this project had not examined at all before this notebook, despite finding
# March 2026's dynamic-tropopause potential-temperature value to be the single
# most anomalous diagnostic anywhere in the mechanism thread
# (`CA_ridging_persistence_dt_theta.ipynb`), which is exactly the kind of
# signature stratosphere-troposphere coupling could plausibly produce.
#
# U_60N,10hPa (the classic major-sudden-stratospheric-warming index: a
# reversal to easterly defines an SSW) and polar-cap Z at 10/50 hPa (the
# Baldwin & Dunkerton 2001 polar-cap-height framing, often a cleaner
# coupling diagnostic than the single-point wind index) are both computed,
# at both the classic upper-stratosphere level (10 hPa) and a lower level
# closer to the tropopause (50 hPa, often more directly relevant to downward
# coupling).
#
# Usage:  python get_strat_polar.py <year>
#
# Output: one NetCDF file with 8 daily scalar series (u_60N and z_polarcap,
# at 10 and 50 hPa, plus the reverse pairing z_60N/u_polarcap for completeness)
# on a continuous Dec(year-1)-Apr(year) time axis.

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

LAT_S, LAT_N = 50.0, 90.0   # covers both the 60N zonal-wind point and the 60-90N polar cap
LON_W, LON_E = 0.0, 360.0   # full circle -- both diagnostics need a true zonal/area mean
LEVELS = [10.0, 50.0]


def read_one_pl_day(args):
    flnm, varname = args
    with xr.open_dataset(flnm, engine='netcdf4') as ds:
        da = ds[varname].sel(
            level=LEVELS,
            latitude=slice(LAT_N, LAT_S),
            longitude=slice(LON_W, LON_E),
        ).mean(dim='time').load()   # (level, latitude, longitude), daily mean
    return da


def extract_pl_var(year, month, varcode, grid, varname):
    yyyymm = f'{year}{month:02d}'
    pattern = os.path.join(dir_pl, yyyymm, f'e5.oper.an.pl.{varcode}.ll025{grid}.*.nc')
    flnms = sorted(glob.glob(pattern))
    if not flnms:
        print(f'WARNING: no files found for {yyyymm} ({varcode})')
        return [], []
    tasks = [(f, varname) for f in flnms]
    with ProcessPoolExecutor(max_workers=8) as ex:
        results = list(ex.map(read_one_pl_day, tasks))
    day_strs = [os.path.basename(f).split('.')[-2].split('_')[0][:8] for f in flnms]
    return results, day_strs


def zonal_mean_at_lat(da, lat):
    """True zonal mean (average over all longitudes) at the grid point nearest `lat`."""
    return da.sel(latitude=lat, method='nearest').mean(dim='longitude')


def polar_cap_mean(da, lat_lo=60.0, lat_hi=90.0):
    """Cosine-latitude-weighted mean over the polar cap (all longitudes)."""
    sub = da.sel(latitude=slice(lat_hi, lat_lo))
    weights = np.cos(np.deg2rad(sub.latitude))
    return sub.weighted(weights).mean(dim=('latitude', 'longitude'))


def check_day_strs_match(named_day_strs):
    """named_day_strs: dict of varname -> day_strs list, each from a separate
    per-variable RDA file tree (Z and U are stored as entirely separate archives,
    so one can be missing a day the other has -- a real possibility across a
    36-year pull, e.g. a partial outage or late-arriving reprocessed day). Without
    this check, assigning one variable's time coordinate to another (or an xr.merge
    outer join) would silently mislabel/NaN-fill the missing variable on that day
    instead of flagging it."""
    all_days = set().union(*(set(d) for d in named_day_strs.values()))
    for varname, days in named_day_strs.items():
        missing = sorted(all_days - set(days))
        if missing:
            print(f'WARNING: {varname} is missing {len(missing)} day(s) the other '
                  f'variable(s) have: {missing[:5]}{"..." if len(missing) > 5 else ""}')


def main():
    year = int(sys.argv[1])
    flnm_o = os.path.join(dir_o, f'strat_polar_{year}.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    # (calendar_year, month) pairs: Dec of the preceding year, then Jan-Apr of `year`
    ym_pairs = [(year - 1, 12)] + [(year, m) for m in [1, 2, 3, 4]]

    var_specs = [('128_129_z', 'sc', 'Z'), ('128_131_u', 'uv', 'U')]
    all_das, all_strs = {v: [] for _, _, v in var_specs}, {v: [] for _, _, v in var_specs}
    for varcode, grid, varname in var_specs:
        das, strs = [], []
        for cal_year, month in ym_pairs:
            print(f'{year}: extracting {varname} for {cal_year}-{month:02d} ...')
            d, s = extract_pl_var(cal_year, month, varcode, grid, varname)
            das.extend(d)
            strs.extend(s)
        all_das[varname] = das
        all_strs[varname] = strs

    # [Fixed 2026-11-26] previously built one shared `time_index` from Z's day list alone
    # and assigned it positionally to BOTH Z and U -- if the two separate per-variable RDA
    # archives were missing the same NUMBER of days but on DIFFERENT dates (plausible across
    # a 36-year pull), this would silently mislabel every U-derived series with the wrong
    # calendar dates, with no error raised (same bug class check_day_strs_match exists to
    # catch elsewhere in this project, e.g. get_z500_t700_ca.py/get_upstream_pv_theta.py).
    # Each variable now gets its own time index built from its own day list -- fixing the
    # original bug (dates are now correctly matched by calendar day, not position), verified
    # with a synthetic mismatched-date test. [Fixed 2026-11-27] This comment previously claimed
    # the two variables are combined via "an outer-join xr.merge," which is not what the code
    # below does and overstated what's retained: `out` is built via sequential item assignment
    # (`out[name] = dataarray`), not xr.merge. The FIRST variable assigned below (U) fixes the
    # dataset's own time axis; Z (assigned after) is then silently reindexed onto U's axis --
    # any date present only in Z's own day list is dropped entirely (not NaN-padded and kept,
    # the way a true outer join would), while a date present only in U's day list surfaces as
    # NaN for the Z-derived variables instead. check_day_strs_match (next line) only prints a
    # warning on a count/date mismatch -- it does not raise or otherwise stop a drop from
    # happening, so a mismatch is visible to a human reading the log, not prevented.
    check_day_strs_match(all_strs)
    z_time = pd.to_datetime(all_strs['Z'], format='%Y%m%d')
    u_time = pd.to_datetime(all_strs['U'], format='%Y%m%d')

    z_all = (xr.concat(all_das['Z'], dim='time').assign_coords(time=z_time).sortby('time') / G)
    u_all = xr.concat(all_das['U'], dim='time').assign_coords(time=u_time).sortby('time')

    out = xr.Dataset()
    for lev in LEVELS:
        lev_tag = f'{int(lev)}hpa'
        z_lev = z_all.sel(level=lev)
        u_lev = u_all.sel(level=lev)
        out[f'u_60N_{lev_tag}'] = zonal_mean_at_lat(u_lev, 60.0).drop_vars('level', errors='ignore')
        out[f'z_polarcap_{lev_tag}'] = polar_cap_mean(z_lev).drop_vars('level', errors='ignore')
        out[f'z_60N_{lev_tag}'] = zonal_mean_at_lat(z_lev, 60.0).drop_vars('level', errors='ignore')
        out[f'u_polarcap_{lev_tag}'] = polar_cap_mean(u_lev).drop_vars('level', errors='ignore')

    out.attrs['script'] = 'get_strat_polar.py'
    out.attrs['box'] = f'lat {LAT_S}-{LAT_N}, full longitude circle'
    out.attrs['span'] = f'Dec {year - 1} - Apr {year}'
    out.attrs['levels_hpa'] = str(LEVELS)
    out.attrs['units'] = 'u_* in m/s; z_* in m (geopotential height)'

    print(flnm_o)
    out.to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
