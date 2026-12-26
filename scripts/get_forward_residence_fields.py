#!/usr/bin/env python3
"""Fetch ERA5 fields for FORWARD in-ridge residence trajectories, historical n=48.

WHY: the backward-trajectory fields (analog_/population_trajectory_fields_*.nc) span
[onset-7, onset+5] and seed at day5 = the LAST timestep, so they contain NO forward
data -- the post-arrival in-ridge residence (reviewer's radiative-cooling-after-
arrival clause) cannot be integrated from them. scripts/forward_inridge_residence_2026.py
already answered this for the 2026 pair using the existing wide 2026 file; this script
provisions the equivalent forward fields for the 48 historical ridging episodes so the
residence θ_e/MSE cooling can be put on population scale.

TWO deliberate differences from get_analog_trajectory_fields.py:
  * WINDOW is forward: [onset+5 - 1 d, onset+5 + RESID_DAYS + 1 d] (buffer each side for
    RK4 half-steps / interpolation), vs the backward [onset-7, onset+5].
  * DOMAIN is extended EAST. The 2026 forward run found 84-100% of parcels exit the
    250E (=110W) east edge within hours-to-days as they descend and advect downstream
    off the ridge; to FOLLOW multi-day residence the grid must reach well east of CONUS.
    LON_E extended 250 -> 300. (West edge pulled to 180: forward residence parcels do
    not go deep-west, so the deep-tropical 140E reach of the backward fetch is unneeded.)

Episode catalog + array convention identical to peak_24h_thetae_n48.py / the n=48
kinematic split (ca_z500_t700_events_1990-2025_detrended_mindur5.csv, threshold_sd==1,
'500 hPa height (ridging)', sorted by start_date -> array index 1-48).

Usage:  python get_forward_residence_fields.py <array_index 1-48>
Output: forward_residence_fields_<label>.nc (hourly, 11 levels, u/v/w/t/q), east-extended.

NOTE: NOT yet submitted -- needs HPC approval. The 2026 pair (the scientifically central
cases) is already done from existing data without this fetch.
"""
import os, sys, glob
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd, xarray as xr

dir_pl = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.pl/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'
EVENTS = dir_o + 'ca_z500_t700_events_1990-2025_detrended_mindur5.csv'

# East-extended residence domain (see module docstring).
LAT_S, LAT_N = 10.0, 65.0
LON_W, LON_E = 180.0, 300.0
LEVELS = [1000.0, 925.0, 850.0, 700.0, 600.0, 500.0, 400.0, 300.0, 250.0, 200.0, 150.0]

WIN_PRE = 1          # days before day5 (RK4 half-step buffer)
RESID_DAYS = 10
WIN_POST = RESID_DAYS + 1   # days after day5 (residence + buffer)

VARS = [
    ('128_131_u', 'uv', 'U', 'u', 'm/s', 'hourly zonal wind'),
    ('128_132_v', 'uv', 'V', 'v', 'm/s', 'hourly meridional wind'),
    ('128_135_w', 'sc', 'W', 'w', 'Pa/s', 'hourly vertical velocity (omega)'),
    ('128_130_t', 'sc', 'T', 't', 'K', 'hourly temperature'),
    ('128_133_q', 'sc', 'Q', 'q', 'kg/kg', 'hourly specific humidity'),
]


def load_events():
    ev = pd.read_csv(EVENTS, parse_dates=['start_date', 'end_date'])
    ev = ev[(ev.threshold_sd == 1) & (ev.variable == '500 hPa height (ridging)')].copy()
    ev = ev.sort_values('start_date').reset_index(drop=True)
    assert len(ev) == 48, f'expected 48, got {len(ev)}'
    ev['label'] = ev.start_date.dt.strftime('%Y%m%d')
    ev['day5'] = ev.start_date + pd.Timedelta(days=5)
    return ev


def read_one_file(args):
    flnm, varname = args
    with xr.open_dataset(flnm, engine='netcdf4') as ds:
        da = ds[varname].sel(level=LEVELS, latitude=slice(LAT_N, LAT_S),
                             longitude=slice(LON_W, LON_E)).load()
    return da


def month_range(start, end):
    return [(p.year, p.month) for p in pd.period_range(start, end, freq='M')]


def extract_var(start_date, end_date, varcode, grid, varname, out_name):
    day_das, day_strs = [], []
    for year, month in month_range(start_date, end_date):
        yyyymm = f'{year}{month:02d}'
        flnms = sorted(glob.glob(os.path.join(dir_pl, yyyymm,
                       f'e5.oper.an.pl.{varcode}.ll025{grid}.*.nc')))
        if not flnms:
            print(f'WARNING: no files for {yyyymm} ({varcode})'); continue
        kept = []
        for f in flnms:
            d = pd.Timestamp(os.path.basename(f).split('.')[-2].split('_')[0][:8])
            if start_date <= d <= end_date:
                kept.append((f, d))
        if not kept:
            continue
        with ProcessPoolExecutor(max_workers=8) as ex:
            results = list(ex.map(read_one_file, [(f, varname) for f, _ in kept]))
        day_das.extend(results); day_strs.extend(d for _, d in kept)
    full = xr.concat(day_das, dim='time').sortby('time').rename(out_name)
    print(f'{out_name}: {len(day_strs)} day-files, shape {full.shape}')
    return full


def main():
    idx = int(sys.argv[1])
    ev = load_events().iloc[idx - 1]
    label = ev.label
    start_date = ev.day5 - pd.Timedelta(days=WIN_PRE)
    end_date = ev.day5 + pd.Timedelta(days=WIN_POST)
    flnm_o = os.path.join(dir_o, f'forward_residence_fields_{label}.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping'); return
    print(f'Episode {idx}/48: {label} (onset {ev.start_date.date()}, day5 {ev.day5.date()}), '
          f'forward window {start_date.date()} to {end_date.date()}, lon {LON_W}-{LON_E}E')
    out = {}
    for varcode, grid, varname, out_name, units, desc in VARS:
        da = extract_var(start_date, end_date, varcode, grid, varname, out_name)
        da.attrs.update(units=units, description=desc)
        out[out_name] = da
    ds_out = xr.merge(list(out.values()))
    ds_out.attrs.update(script='get_forward_residence_fields.py', episode_label=label,
                        episode_onset=str(ev.start_date.date()), day5=str(ev.day5.date()),
                        box=f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (east-extended residence domain)',
                        levels_hPa=str(LEVELS),
                        date_range=f'{start_date.date()} to {end_date.date()}, hourly (FORWARD from day5)',
                        purpose='Forward in-ridge residence trajectory input; tests post-arrival '
                                'radiative/subsident theta_e-MSE cooling on the historical n=48 population.')
    print(flnm_o)
    ds_out.to_netcdf(flnm_o)


if __name__ == '__main__':
    main()
