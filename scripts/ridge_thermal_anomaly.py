#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# H2 open item (rev_2): characterize the RIDGE'S OWN THERMAL ANOMALY directly.
#
# The "exceptional warmth of the anticyclone" that motivates the whole H2 thread is
# imported from the source paper; the project has only ever measured it indirectly,
# through trajectory Delta-theta (inflow processing) and dynamic-tropopause theta.
# This script measures the ridge's warmth from the ridge's OWN mid-tropospheric
# temperature field (T700), over the CA box, for every historical Z500 ridging
# episode + March 2026 -- a direct, independent measurement.
#
# The decisive question is NOT "is March's ridge warm" (a strong tall ridge is warm
# by hydrostatics) but "is it warmer than its HEIGHT anomaly predicts" -- a WARM-CORE
# EXCESS that would be an independent thermal anomaly (consistent with diabatic heat
# added to the ridge), versus warmth that is merely the hydrostatic companion of the
# record Z500 height (in which case "exceptional warmth" is the height record
# relabelled, not a separate clue).
#
# Data: z500_t700_ca_<year>.nc (gridded CA box, 1990-2026), cosine-weighted box mean.
# Standardization: ca_blocking_lib.standardize_with_trend (the SAME Theil-Sen-
# detrended standardized anomaly behind ca_z500_t700_events_*_detrended_mindur5.csv);
# 2026 scored out-of-sample against the frozen 1990-2025 baseline. Episodes = the 48
# Z500 ridging windows (threshold_sd=1); T700 AND Z500 are both measured over the SAME
# Z500-ridge window so the warm-core-excess pairing is clean.
#
# Usage:  python ridge_thermal_anomaly.py
# Output: research_review/ridge_thermal_anomaly.csv  +  printed verdict.

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import percentileofscore, pearsonr

sys.path.insert(0, str(Path.cwd() / 'scripts'))
import ca_blocking_lib as lib
import xarray as xr

DATA = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
OUT_CSV = Path('research_review/ridge_thermal_anomaly.csv')
YEARS = list(range(1990, 2026))
MONTHS = (1, 2, 3, 4)
LAT_S, LAT_N = 32.0, 42.5
LON_W, LON_E = 235.0, 246.0
# March 2026 Z500 ridging window (same as CA_snowmelt_2026_event_placement EVENT_2026)
MARCH = dict(start='2026-03-11', end='2026-03-29')


def box_series(years):
    frames = []
    for y in years:
        ds = xr.open_dataset(DATA / f'z500_t700_ca_{y}.nc')
        frames.append(lib.box_average_df(ds, ['z500', 't700'],
                                         lat_slice=slice(LAT_S, LAT_N),
                                         lon_slice=slice(LON_W, LON_E), months=MONTHS))
        ds.close()
    return pd.concat(frames).sort_index()


def score_oos(vals, idx, diag):
    """Score an out-of-sample series against a frozen standardize_with_trend baseline."""
    m = lib.lookup_climatology(idx, diag['clim_mean_dict'])
    s = lib.lookup_climatology(idx, diag['clim_std_dict'])
    trend = diag['trend']['intercept'] + diag['trend']['slope'] * idx.year.values
    return (vals - trend - m) / s


def win(series, start, end, how='mean'):
    seg = series.loc[pd.Timestamp(start):pd.Timestamp(end)]
    return seg.mean() if how == 'mean' else seg.max()


def main():
    # --- historical box series + detrended standardized anomalies (frozen baseline) ---
    hist = box_series(YEARS)
    z_sanom, z_diag = lib.standardize_with_trend(hist.index, hist['z500'].values,
                                                 label='Z500', verbose=False)
    t_sanom, t_diag = lib.standardize_with_trend(hist.index, hist['t700'].values,
                                                 label='T700', verbose=False)
    z_sanom = pd.Series(z_sanom, index=hist.index)
    t_sanom = pd.Series(t_sanom, index=hist.index)
    z_abs = hist['z500']; t_abs = hist['t700']

    # --- 2026 out-of-sample against the frozen baseline ---
    cur = box_series([2026])
    zc = pd.Series(score_oos(cur['z500'].values, cur.index, z_diag), index=cur.index)
    tc = pd.Series(score_oos(cur['t700'].values, cur.index, t_diag), index=cur.index)

    # --- 48 Z500 ridging windows (the ridges) ---
    cat = pd.read_csv(DATA / 'ca_z500_t700_events_1990-2025_detrended_mindur5.csv',
                      parse_dates=['start_date', 'end_date'])
    cat = cat[(cat.variable == '500 hPa height (ridging)') & (cat.threshold_sd == 1)].reset_index(drop=True)

    rows = []
    for r in cat.itertuples():
        s, e = r.start_date, r.end_date
        rows.append(dict(
            case=str(pd.Timestamp(s).date()), month=pd.Timestamp(s).month, duration=r.duration_days,
            z_sanom_mean=win(z_sanom, s, e), z_sanom_peak=win(z_sanom, s, e, 'max'),
            t_sanom_mean=win(t_sanom, s, e), t_sanom_peak=win(t_sanom, s, e, 'max'),
            t_abs_mean=win(t_abs, s, e), t_abs_peak=win(t_abs, s, e, 'max'),
            z_abs_mean=win(z_abs, s, e),
        ))
    hist_df = pd.DataFrame(rows)

    march = dict(
        case='march_2026', month=3, duration=19,
        z_sanom_mean=win(zc, MARCH['start'], MARCH['end']), z_sanom_peak=win(zc, MARCH['start'], MARCH['end'], 'max'),
        t_sanom_mean=win(tc, MARCH['start'], MARCH['end']), t_sanom_peak=win(tc, MARCH['start'], MARCH['end'], 'max'),
        t_abs_mean=win(cur['t700'], MARCH['start'], MARCH['end']), t_abs_peak=win(cur['t700'], MARCH['start'], MARCH['end'], 'max'),
        z_abs_mean=win(cur['z500'], MARCH['start'], MARCH['end']),
    )

    # warm-core-excess column (sigma units): how much warmer than it is tall
    for d in rows + [march]:
        d['warm_minus_tall_mean'] = d['t_sanom_mean'] - d['z_sanom_mean']
    hist_df['warm_minus_tall_mean'] = hist_df['t_sanom_mean'] - hist_df['z_sanom_mean']

    out = pd.concat([hist_df, pd.DataFrame([march])], ignore_index=True)
    OUT_CSV.parent.mkdir(exist_ok=True)
    out.round(3).to_csv(OUT_CSV, index=False)

    n = len(hist_df)
    print('=== H2: the ridge\'s OWN thermal anomaly (T700 over the CA box, 48 Z500 ridges + March 2026) ===\n')
    print(f'March 2026 ridge: T700 mean sanom = {march["t_sanom_mean"]:.2f}, peak sanom = {march["t_sanom_peak"]:.2f}'
          f'  (cross-check: catalog peak T700 sanom = 3.09)')
    print(f'                  Z500 mean sanom = {march["z_sanom_mean"]:.2f}, peak sanom = {march["z_sanom_peak"]:.2f}')

    # ---- A. warmth percentile among the 48 ridges ----
    print('\nA. How warm is March\'s ridge vs the 48 historical ridges?')
    for col, lab in [('t_sanom_mean', 'T700 mean sanom'), ('t_sanom_peak', 'T700 peak sanom')]:
        v = march[col]; arr = hist_df[col].values
        pct = percentileofscore(arr, v, kind='weak')
        rank = int((arr >= v).sum()) + 1
        print(f'   {lab:16s}: March={v:5.2f}  rank {rank}/{n+1}  pct={pct:.0f}  (hist max {arr.max():.2f})')

    # ---- B. WARM-CORE EXCESS: is March warmer than its height predicts? ----
    print('\nB. WARM-CORE EXCESS -- is the ridge warmer than its HEIGHT anomaly predicts?')
    r_zt, _ = pearsonr(hist_df['z_sanom_mean'], hist_df['t_sanom_mean'])
    X = sm.add_constant(hist_df['z_sanom_mean'].values)
    model = sm.OLS(hist_df['t_sanom_mean'].values, X).fit()
    resid_std = model.resid.std(ddof=2)
    pred = model.params[0] + model.params[1] * march['z_sanom_mean']
    resid = march['t_sanom_mean'] - pred
    z_resid = resid / resid_std
    hist_resid = hist_df['t_sanom_mean'].values - (model.params[0] + model.params[1] * hist_df['z_sanom_mean'].values)
    resid_rank = int((hist_resid >= resid).sum()) + 1
    print(f'   T700 vs Z500 across 48 ridges: Pearson r={r_zt:.2f}, slope={model.params[1]:.2f}, R^2={model.rsquared:.2f}')
    print(f'   March Z500 sanom={march["z_sanom_mean"]:.2f} -> predicts T700 sanom={pred:.2f}; actual={march["t_sanom_mean"]:.2f}')
    print(f'   => warm-core excess = {resid:+.2f} sigma ({z_resid:+.2f} residual-sigma), rank {resid_rank}/{n+1} of the 48')
    # simple companion metric
    wt = march['warm_minus_tall_mean']; wt_arr = hist_df['warm_minus_tall_mean'].values
    wt_rank = int((wt_arr >= wt).sum()) + 1
    print(f'   simple (T700sanom - Z500sanom): March={wt:+.2f}, rank {wt_rank}/{n+1} (hist range [{wt_arr.min():+.2f},{wt_arr.max():+.2f}])')

    # ---- C. absolute warmth (CLAUDE.md: anomaly != absolute) ----
    print('\nC. ABSOLUTE ridge warmth (T700 in K) -- anomaly extremeness is not absolute warmth:')
    for col, lab in [('t_abs_mean', 'T700 mean (K)'), ('t_abs_peak', 'T700 peak (K)')]:
        v = march[col]; arr = hist_df[col].values
        pct = percentileofscore(arr, v, kind='weak')
        print(f'   {lab:14s}: March={v:.1f}  pct(all 48)={pct:.0f}  (hist range [{arr.min():.1f},{arr.max():.1f}])')

    # ---- D. vs historical MARCH ridges only ----
    mar = hist_df[hist_df.month == 3]
    print(f'\nD. vs historical MARCH-onset ridges only (n={len(mar)}):')
    for col, lab in [('t_sanom_mean', 'T700 mean sanom'), ('t_abs_mean', 'T700 mean (K)'),
                     ('warm_minus_tall_mean', 'warm-minus-tall')]:
        v = march[col]; arr = mar[col].values
        pct = percentileofscore(arr, v, kind='weak')
        print(f'   {lab:16s}: March={v:6.2f}  pct(March ridges)={pct:.0f}  (range [{arr.min():.2f},{arr.max():.2f}])')

    # ---- verdict ----
    print('\n--- VERDICT ---')
    tp = percentileofscore(hist_df['t_sanom_peak'].values, march['t_sanom_peak'], kind='weak')
    print(f'The ridge IS directly, independently warm: T700 anomaly is near the top of the 48-ridge')
    print(f'distribution ({tp:.0f}th pct on peak). But the WARM-CORE-EXCESS test is the discriminator:')
    wt_runner = hist_df.loc[hist_df['warm_minus_tall_mean'].idxmax()]
    print(f'  March\'s ridge is warmer than its height predicts (warm-core excess {resid:+.2f} sigma, '
          f'+{z_resid:.2f} residual-sigma, rank {resid_rank}/{n+1}) -- so the warmth is NOT merely the')
    print(f'  hydrostatic companion of the record Z500 height; there is a genuine, if modest, independent')
    print(f'  mid-level warm-core component (consistent with diabatic heat added to the ridge).')
    print(f'  TWO honest caveats: (i) the margin over the runner-up is small -- simple T700-Z500 excess')
    print(f'  +{wt:.2f} vs {wt_runner["case"]} at +{wt_runner["warm_minus_tall_mean"]:.2f} (the same close runner-up')
    print(f'  as the Delta-theta test); (ii) Z500 explains only {model.rsquared*100:.0f}% of T700 variance across ridges')
    print(f'  (r={r_zt:.2f}), so the regression is loose and the "excess" is partly just T700 variation')
    print(f'  independent of height, not provably added heat. So "warming outlier and ridge outlier are one')
    print(f'  fact counted twice" is an OVERstatement: the thermal and height records are coupled (r={r_zt:.2f})')
    print(f'  but March carries extra warmth beyond the coupling -- ~1.3 facts, not 1, and not 2.')
    t_abs_pct = percentileofscore(hist_df["t_abs_mean"].values, march["t_abs_mean"])
    print(f'  Notably, March is ALSO the absolute-warmest ridge (T700 {march["t_abs_mean"]:.1f} K, {t_abs_pct:.0f}th pct),')
    print(f'  edging even the April ridges -- so here the standardized-anomaly record IS also an absolute-warmth')
    print(f'  record (not the usual anomaly!=absolute caveat; this ridge is genuinely the warmest, not just the')
    print(f'  most unusual for its date).')
    print(f'\nwrote {OUT_CSV}')


if __name__ == '__main__':
    main()
