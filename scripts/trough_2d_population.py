#!/usr/bin/env python
"""
H2 item 1 population context -- is a sub-20N upstream trough climatologically COMMON, or
is March's (absence of one, per trough_2d_tracking_tutt.py) typical? Runs the same 2D
trough detector over all 48 historical Z500 ridging onset windows and reports the
fraction whose upstream sector contains a genuine 2D trough center south of 20N. Builds
the gridded Z300 climatology ONCE (not per-episode), then loops.

Reuses trough_2d_tracking_tutt.detect_troughs_2d + ROI/threshold constants and
ca_blocking_lib's climatology, so the detection is identical to the March run.

Run on a compute node (loads 37 yrs of -5..65N Z300 for the climatology).
Outputs research_review/trough_2d_population.csv + a fraction verdict.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import ca_blocking_lib as lib  # noqa: E402
import trough_2d_tracking_tutt as T  # reuse detect_troughs_2d + constants  # noqa: E402

DATA_DIR = T.DATA_DIR
OUT_DIR = T.OUT_DIR
FIT_YEARS = T.FIT_YEARS
CLIM_WINDOW = T.CLIM_WINDOW
CATALOG = DATA_DIR / 'ca_z500_t700_events_1990-2025_detrended_mindur5.csv'


def concat_lat(main, south, var):
    out = xr.concat([south[var], main[var]], dim='latitude')
    _, idx = np.unique(out.latitude.values, return_index=True)
    return out.isel(latitude=idx).sortby('latitude')


def load_z300_all():
    years = FIT_YEARS + [2026]
    up = lib.open_yearly_dataset([DATA_DIR / f'upstream_pacific_{y}.nc' for y in years])
    zs = lib.open_yearly_dataset([DATA_DIR / f'z300_south_ext_{y}.nc' for y in years])
    return concat_lat(up, zs, 'z300').sortby('longitude').load()


def main():
    print('loading 37-yr Z300 + building climatology once ...', flush=True)
    z300 = load_z300_all()
    tidx = pd.to_datetime(z300.time.values)
    fit = np.isin(tidx.year, FIT_YEARS)
    clim = lib.climatology_dict(tidx[fit], z300.values[fit], window=CLIM_WINDOW, compute_std=False)

    def anomaly(onset_start, window=5):
        start = pd.Timestamp(onset_start)
        days = pd.date_range(start, start + pd.Timedelta(days=window - 1), freq='D')
        win = z300.sel(time=days)
        cw = lib.lookup_climatology(pd.DatetimeIndex(win.time.values), clim)
        anom = win.values.mean(axis=0) - cw.mean(axis=0)
        return xr.DataArray(anom, coords={'latitude': z300.latitude, 'longitude': z300.longitude},
                            dims=['latitude', 'longitude'])

    cat = pd.read_csv(CATALOG)
    rid = cat[cat.variable == '500 hPa height (ridging)'].copy()
    rid['label'] = pd.to_datetime(rid.start_date).dt.strftime('%Y%m%d')

    rows = []
    for r in rid.itertuples():
        a = anomaly(r.start_date)
        tr = T.detect_troughs_2d(a)
        south = tr[tr.south_of_20N] if len(tr) else tr
        rows.append(dict(label=r.label,
                         n_trough=len(tr),
                         has_sub20N=bool(len(south) > 0),
                         deepest_sub20N_m=round(float(south.depth_m.min()), 1) if len(south) else np.nan,
                         deepest_sub20N_lat=round(float(south.sort_values('depth_m').iloc[0].lat), 2) if len(south) else np.nan))
    df = pd.DataFrame(rows)
    OUT_DIR.mkdir(exist_ok=True)
    df.to_csv(OUT_DIR / 'trough_2d_population.csv', index=False)

    frac = df.has_sub20N.mean()
    print('\n==== VERDICT ====')
    print(f'{int(df.has_sub20N.sum())}/{len(df)} historical ridging onset windows have a genuine '
          f'2D trough center south of 20N ({100*frac:.0f}%).')
    print(f'So an equatorward (<20N) upstream trough is '
          f'{"COMMON" if frac > 0.5 else "UNCOMMON" if frac < 0.25 else "occasional"} in the population; '
          f'March 2026 (none in its onset window, per trough_2d_tracking_tutt) is '
          f'{"typical" if frac < 0.5 else "atypical"}.')
    print(df.to_string(index=False))
    print(f'CSV -> {OUT_DIR / "trough_2d_population.csv"}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
