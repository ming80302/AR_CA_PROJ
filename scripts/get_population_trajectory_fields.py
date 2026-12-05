#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# Population-scale extension of get_analog_trajectory_fields.py: instead of the
# 5 pre-registered per-decade analogs, fetch hourly, multi-level U/V/omega(W)/T/Q
# for ALL 48 historical Z500 ridging episodes in
# ca_z500_t700_events_1990-2025_detrended_mindur5.csv. This is the "population-
# scale real trajectory fetch" CA_ridging_persistence_analog_trajectory_ensemble.ipynb
# and research_review/hypothesis2_report.html both flag as the deprioritized
# "expensive lever" needed to give the n=7 warming-vs-DT-theta dose-response test
# (march_vs_latefeb_trajectory_ensemble.ipynb / analog_trajectory_ensemble.ipynb)
# real statistical power.
#
# Same schema as get_analog_trajectory_fields.py (same domain, same 11 levels,
# same five variables, same [onset-7, onset+5] window convention) -- reused
# verbatim, parameterized over the full 48-event catalog instead of 5 hardcoded
# episodes. Output filenames match get_analog_trajectory_fields.py's convention
# exactly (analog_trajectory_fields_<YYYYMMDD>.nc), so the 5 episodes already
# fetched by that script are detected and skipped, not re-fetched.
#
# Usage:  python get_population_trajectory_fields.py <array_index 1-48>
#
# Output: one NetCDF per episode, analog_trajectory_fields_<label>.nc, hourly,
# 11 levels, same five variables as get_analog_trajectory_fields.py.

import os
import sys
import glob
from concurrent.futures import ProcessPoolExecutor

import pandas as pd
import xarray as xr

dir_pl = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.pl/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'

CATALOG = os.path.join(dir_o, 'ca_z500_t700_events_1990-2025_detrended_mindur5.csv')

# Same domain as get_analog_trajectory_fields.py / get_trajectory_fields.py --
# already proven wide enough south (-5N) to capture a deep-tropical trajectory
# origin without clipping.
LAT_S, LAT_N = -5.0, 65.0
LON_W, LON_E = 140.0, 250.0

# Same 11 levels as get_analog_trajectory_fields.py -- boundary layer through
# upper-tropospheric ridge outflow, all standard ERA5 pressure levels.
LEVELS = [1000.0, 925.0, 850.0, 700.0, 600.0, 500.0, 400.0, 300.0, 250.0, 200.0, 150.0]

VARS = [
    ('128_131_u', 'uv', 'U', 'u', 'm/s', 'hourly zonal wind'),
    ('128_132_v', 'uv', 'V', 'v', 'm/s', 'hourly meridional wind'),
    ('128_135_w', 'sc', 'W', 'w', 'Pa/s', 'hourly vertical velocity (omega)'),
    ('128_130_t', 'sc', 'T', 't', 'K', 'hourly temperature'),
    ('128_133_q', 'sc', 'Q', 'q', 'kg/kg', 'hourly specific humidity'),
]


def load_episodes():
    df = pd.read_csv(CATALOG)
    df = df[df['variable'] == '500 hPa height (ridging)'].copy()
    df['start_date'] = pd.to_datetime(df['start_date'])
    df = df.sort_values('start_date').reset_index(drop=True)
    assert len(df) == 48, f'expected 48 Z500 events, got {len(df)}'
    return df


def read_one_file(args):
    flnm, varname = args
    with xr.open_dataset(flnm, engine='netcdf4') as ds:
        da = ds[varname].sel(
            level=LEVELS,
            latitude=slice(LAT_N, LAT_S),
            longitude=slice(LON_W, LON_E),
        ).load()
    return da


def month_range(start, end):
    months = pd.period_range(start, end, freq='M')
    return [(p.year, p.month) for p in months]


def extract_var(start_date, end_date, varcode, grid, varname, out_name):
    day_das, day_strs = [], []
    for year, month in month_range(start_date, end_date):
        yyyymm = f'{year}{month:02d}'
        pattern = os.path.join(dir_pl, yyyymm, f'e5.oper.an.pl.{varcode}.ll025{grid}.*.nc')
        flnms = sorted(glob.glob(pattern))
        if not flnms:
            print(f'WARNING: no files found for {yyyymm} ({varcode})')
            continue
        kept = []
        for f in flnms:
            yyyymmdd = os.path.basename(f).split('.')[-2].split('_')[0][:8]
            d = pd.Timestamp(yyyymmdd)
            if start_date <= d <= end_date:
                kept.append((f, yyyymmdd))
        if not kept:
            continue
        tasks = [(f, varname) for f, _ in kept]
        with ProcessPoolExecutor(max_workers=8) as ex:
            results = list(ex.map(read_one_file, tasks))
        day_das.extend(results)
        day_strs.extend(d for _, d in kept)

    full = xr.concat(day_das, dim='time').sortby('time')
    full = full.rename(out_name)
    print(f'{out_name}: {len(day_strs)} day-files, shape {full.shape}')
    return full, day_strs


def check_day_strs_match(named_day_strs):
    all_days = set().union(*(set(d) for d in named_day_strs.values()))
    for varname, days in named_day_strs.items():
        missing = sorted(all_days - set(days))
        if missing:
            print(f'WARNING: {varname} is missing {len(missing)} day(s) the other '
                  f'variable(s) have: {missing[:5]}{"..." if len(missing) > 5 else ""}')


def main():
    idx = int(sys.argv[1])  # 1-48
    episodes = load_episodes()
    row = episodes.iloc[idx - 1]
    episode_start = row['start_date']
    label = episode_start.strftime('%Y%m%d')

    start_date = episode_start - pd.Timedelta(days=7)
    end_date = episode_start + pd.Timedelta(days=5)

    flnm_o = os.path.join(dir_o, f'analog_trajectory_fields_{label}.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    print(f'Episode {idx}/48: {label} (onset {episode_start.date()}, '
          f'dur={row["duration_days"]}d, peak_sanom={row["peak_sanom"]:.2f}), '
          f'fetch window {start_date.date()} to {end_date.date()}')

    out, out_days = {}, {}
    for varcode, grid, varname, out_name, units, desc in VARS:
        print(f'extracting {out_name} ({desc}) ...')
        da, days = extract_var(start_date, end_date, varcode, grid, varname, out_name)
        da.attrs.update(units=units, description=desc)
        out[out_name] = da
        out_days[out_name] = days

    check_day_strs_match(out_days)
    ds_out = xr.merge(list(out.values()))
    ds_out.attrs['script'] = 'get_population_trajectory_fields.py'
    ds_out.attrs['episode_label'] = label
    ds_out.attrs['episode_onset'] = str(episode_start.date())
    ds_out.attrs['episode_duration_days'] = float(row['duration_days'])
    ds_out.attrs['episode_peak_sanom'] = float(row['peak_sanom'])
    ds_out.attrs['box'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (Pacific-North America, extended south)'
    ds_out.attrs['levels_hPa'] = str(LEVELS)
    ds_out.attrs['date_range'] = f'{start_date.date()} to {end_date.date()}, hourly'
    ds_out.attrs['purpose'] = ('Kinematic back-trajectory input for the full 48-event '
                                'Z500 ridging population, scaling the diabatic-warming '
                                'vs. DT-theta test beyond the n=7 analog pilot.')

    print(flnm_o)
    ds_out.to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
