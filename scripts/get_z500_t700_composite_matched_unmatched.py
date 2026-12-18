#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# Composite gridded (not CA-box-mean) Z500/T700 fields over each of the 41
# Feb-Apr SNOTEL rapid-SWE-decline events in ca_snotel_snowmelt_events_wy1990-2025.csv,
# split by whether the event overlaps a Z500 ridging heat-wave event
# (ca_z500_t700_events_1990-2025_detrended_mindur5.csv) -- same match logic as
# CA_snowmelt_april_vs_janmar_match_test.ipynb.
#
# Motivation: that notebook (and the Hypothesis-1 sweet-spot review built on
# top of it) found that unmatched April melt events are statistically
# indistinguishable in size/duration from matched ones, which only rules out
# "unmatched = smaller/more routine." It says nothing about whether unmatched
# events occur under a genuinely different large-scale circulation, or under
# a noisy/weaker version of the same ridge the CA-box scalar index just missed
# on a technicality. get_z500_t700_ca.py's box-mean index can't distinguish
# these -- it was never a gridded field to begin with. This script pulls the
# actual gridded Z500/T700 structure so a notebook can composite it.
#
# Domain matches get_upstream_pacific.py / get_analog_pv.py's convention (wide
# enough to see an upstream Pacific ridge/trough and a downstream CA signal in
# the same frame, not just the CA box itself).
#
# Each event is composited over its own start_date-end_date window (not just
# its peak day) BEFORE being saved -- i.e. this script saves one Z500/T700
# field per EVENT, already time-averaged over that event's days. A notebook
# then averages events within whatever group it wants (equal weight per
# event, this project's standard convention -- see ca_blocking_lib.py),
# without ever re-touching the raw ERA5 archive.
#
# Usage:  python get_z500_t700_composite_matched_unmatched.py
#
# Output: ca_z500_t700_composite_matched_unmatched.nc -- one Z500/T700 field
# per event (dim: event), plus the event metadata (start_date, end_date,
# month, matched_z500) needed to regroup them, and (n_days_expected,
# n_days_used) so a day silently dropped by a missing ERA5 file (see
# read_day()'s WARNING print) is visible downstream instead of absorbed.

import sys
import os
import glob
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ca_blocking_lib as lib

DIR_ERA5 = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.pl/'
DATA_DIR = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
FLNM_O = DATA_DIR / 'ca_z500_t700_composite_matched_unmatched.nc'

# Same wide Pacific-North America domain as get_upstream_pacific.py/get_analog_pv.py.
LAT_S, LAT_N = 15.0, 65.0
LON_W, LON_E = 140.0, 250.0

G = 9.80665  # m/s^2, geopotential -> geopotential height
VARCODES = {'z500': ('128_129_z', 'Z', 500.0), 't700': ('128_130_t', 'T', 700.0)}


def build_event_catalog():
    """Reproduces the exact matched_z500 flag used by
    CA_snowmelt_april_vs_janmar_match_test.ipynb Section 1, restricted to the
    Feb-Apr window (no Jan events pass the rapid-decline criteria)."""
    melt = pd.read_csv(DATA_DIR / 'ca_snotel_snowmelt_events_wy1990-2025.csv',
                        parse_dates=['start_date', 'end_date'])
    melt['start_date'] = melt.start_date.dt.date
    melt['end_date'] = melt.end_date.dt.date
    melt_janapr = melt[melt.start_date.apply(lambda d: d.month in (1, 2, 3, 4))].reset_index(drop=True)

    hw_A = pd.read_csv(DATA_DIR / 'ca_z500_t700_events_1990-2025_detrended_mindur5.csv',
                        parse_dates=['start_date', 'end_date'])
    hw_A['start_date'] = hw_A.start_date.dt.date
    hw_A['end_date'] = hw_A.end_date.dt.date
    z500_A = hw_A[(hw_A.variable == '500 hPa height (ridging)') & (hw_A.threshold_sd == 1)].reset_index(drop=True)

    _, unmatched = lib.overlapping_pairs(melt_janapr, z500_A, a_prefix='melt', b_prefix='hw')
    melt_janapr['matched_z500'] = ~melt_janapr.index.isin(unmatched.index)
    melt_janapr['month'] = melt_janapr.start_date.apply(lambda d: d.month)

    # The notebook's group masks only test month == 4 or isin([2, 3]) -- a January
    # event would silently match neither, vanishing from every composite with no
    # warning. True today (0 of 41), but unenforced; fail loudly instead of letting
    # a future regenerated catalog slip a January event past every downstream group.
    n_jan = int((melt_janapr.month == 1).sum())
    assert n_jan == 0, (
        f'{n_jan} January event(s) found in the melt catalog -- this script and its '
        'companion notebook only group events into Feb/Mar/Apr buckets. Update '
        'build_event_catalog() and the notebook\'s group masks before proceeding.'
    )
    return melt_janapr


def read_day(args):
    date_str, varkey = args
    varcode, varname, level = VARCODES[varkey]
    yyyymm = date_str[:6]
    pattern = os.path.join(DIR_ERA5, yyyymm, f'e5.oper.an.pl.{varcode}.ll025sc.{date_str}*.nc')
    flnms = sorted(glob.glob(pattern))
    if not flnms:
        return date_str, varkey, None
    with xr.open_dataset(flnms[0]) as ds:
        da = ds[varname].sel(
            level=level,
            latitude=slice(LAT_N, LAT_S),
            longitude=slice(LON_W, LON_E),
        ).mean(dim='time').load()
    return date_str, varkey, da.values


def main():
    if FLNM_O.exists():
        print(FLNM_O, 'already exists, skipping')
        return

    events = build_event_catalog()
    print(f'{len(events)} Feb-Apr events '
          f'({events.matched_z500.sum()} matched, {(~events.matched_z500).sum()} unmatched)')

    event_dates = [pd.date_range(r.start_date, r.end_date).strftime('%Y%m%d').tolist()
                   for _, r in events.iterrows()]
    unique_dates = sorted(set(d for dates in event_dates for d in dates))
    print(f'{len(unique_dates)} unique event-days to extract (x2 variables)')

    tasks = [(d, v) for d in unique_dates for v in VARCODES]
    cache = {}
    with ProcessPoolExecutor(max_workers=8) as ex:
        for date_str, varkey, arr in ex.map(read_day, tasks):
            if arr is None:
                print(f'WARNING: missing file for {date_str} {varkey}')
                continue
            cache[(date_str, varkey)] = arr

    with xr.open_dataset(sorted(glob.glob(os.path.join(
            DIR_ERA5, unique_dates[0][:6], 'e5.oper.an.pl.128_129_z.ll025sc.*.nc')))[0]) as ds:
        sub = ds['Z'].sel(level=500.0, latitude=slice(LAT_N, LAT_S), longitude=slice(LON_W, LON_E))
        lat, lon = sub.latitude.values, sub.longitude.values

    # Track how many of each event's calendar days were actually available, so a
    # missing ERA5 file (silently excluded from the within-event mean below) shows
    # up as a visible n_days_used < n_days_expected rather than being absorbed with
    # no record -- see read_day()'s WARNING print above for which day/variable.
    z500_events, t700_events, n_days_expected, n_days_used = [], [], [], []
    for dates in event_dates:
        z_days = [cache[(d, 'z500')] for d in dates if (d, 'z500') in cache]
        t_days = [cache[(d, 't700')] for d in dates if (d, 't700') in cache]
        n_days_expected.append(len(dates))
        n_days_used.append(min(len(z_days), len(t_days)))
        z500_events.append((np.stack(z_days) / G).mean(axis=0))
        t700_events.append(np.stack(t_days).mean(axis=0))

    n_incomplete = sum(u < e for u, e in zip(n_days_used, n_days_expected))
    if n_incomplete:
        print(f'WARNING: {n_incomplete} event(s) have fewer usable days than their '
              'calendar span -- see n_days_used vs n_days_expected in the saved file.')

    ds_out = xr.Dataset(
        {
            'z500': (('event', 'latitude', 'longitude'), np.stack(z500_events)),
            't700': (('event', 'latitude', 'longitude'), np.stack(t700_events)),
        },
        coords={
            'latitude': lat,
            'longitude': lon,
            'event': np.arange(len(events)),
            'start_date': ('event', events.start_date.astype(str).values),
            'end_date': ('event', events.end_date.astype(str).values),
            'month': ('event', events.month.values),
            'matched_z500': ('event', events.matched_z500.values),
            'n_days_expected': ('event', np.array(n_days_expected)),
            'n_days_used': ('event', np.array(n_days_used)),
        },
    )
    ds_out['z500'].attrs['units'] = 'm'
    ds_out['t700'].attrs['units'] = 'K'
    ds_out.attrs['description'] = (
        'Gridded Z500/T700, time-averaged over each Feb-Apr melt event\'s own '
        'start_date-end_date window (one field per event, equal weight per event). '
        'Group composites (matched vs. unmatched, by month) are computed downstream, '
        'in the companion notebook, from these per-event fields.'
    )
    ds_out.attrs['domain'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E}'
    ds_out.attrs['script'] = 'get_z500_t700_composite_matched_unmatched.py'

    ds_out.to_netcdf(FLNM_O)
    print('saved', FLNM_O)


if __name__ == '__main__':
    main()
