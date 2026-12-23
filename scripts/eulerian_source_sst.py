#!/usr/bin/env python3
"""
Eulerian source-region SST vs ridge-inflow diabatic heating, across the 48 ridge
episodes -- the "closing test" for the reviewer (Chris) comment reproduced in
notebooks/CA_ridging_persistence_sst_moisture_source.ipynb Section 6.

Motivation
----------
Population §10 tested origin SST only via a `min_lat` (deepest-latitude) PROXY,
because the trajectory integrator never saved SST. That proxy cannot see the
*interannual* warm-water (marine-heatwave) signal at fixed latitude -- exactly the
quantity the reviewer's hypothesis needs. This script closes that gap with ACTUAL
ERA5 SST sampled over the subtropical moisture-source region.

Design
------
  target  y = episode inflow heating at 400 hPa. Three metrics:
            - wcb_median   : median dtheta over WCB-like (greatest-ascent) parcels
                             -> the reviewer's "greatest ascent" conditioning (primary)
            - wcb_mean     : mean over WCB-like parcels
            - allseed_mean : mean over all parcels (project's canonical metric)
  predictor x = SST anomaly over a moisture-source footprint, averaged over the
            episode window. Footprints: three fixed subtropical boxes + an
            IVT-weighted (viwve/viwvn) footprint. SST anomaly in three flavors:
            detrended degC and sanom (project standardize_with_trend convention),
            and raw (trend-in) degC for the absolute marine-heatwave angle.
Reports Spearman(x,y) across 47 historical episodes (one has no WCB-like parcel),
partial correlations controlling ridge strength / duration / season for any
nominally-significant cell, March 2026 & Late Feb 2026 placement, and a 2-panel
scatter figure.

Coverage caveat: upstream_pacific_*.nc SST floors at 15 N, so the deep-tropical
(<15 N) leg is unsampled -- this is deliberately the SUBTROPICAL source-region SST,
where the low-level moisture staging for these ridges actually sits.

Outputs (research_review/):
  eulerian_source_sst_n48.csv
  eulerian_source_sst_n48.png
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, pearsonr, rankdata, percentileofscore
warnings.filterwarnings('ignore')

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / 'scripts')); import ca_blocking_lib as lib
DD = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
OUT = REPO / 'research_review'
FIT_YEARS = list(range(1990, 2026)); CLIM_WINDOW = 5

# CA ridge box ~32-42.5N, 235-246E; moisture stages upstream & equatorward.
BOXES = {
    'subtrop_EC':   dict(lat=(15, 32), lon=(185, 235)),  # primary
    'nearcoast':    dict(lat=(20, 35), lon=(205, 240)),
    'central_deep': dict(lat=(15, 30), lon=(160, 210)),
}
IVT_REGION = dict(lat=(15, 40), lon=(150, 240))
CASE_2026 = {'march_day5':   ('2026-03-11', '2026-03-29'),
             'latefeb_day5': ('2026-02-23', '2026-03-01')}


def load_targets_and_windows():
    summ = pd.read_csv(DD / 'population_trajectory_summary_n48.csv')
    w400 = summ[(summ.level == 400) & summ.wcb_like]; all400 = summ[summ.level == 400]
    targets = pd.DataFrame({
        'wcb_median':   w400.groupby('case').dtheta.median(),
        'wcb_mean':     w400.groupby('case').dtheta.mean(),
        'allseed_mean': all400.groupby('case').dtheta.mean(),
    })
    cat = pd.read_csv(DD / 'ca_z500_t700_events_1990-2025_detrended_mindur5.csv',
                      parse_dates=['start_date', 'end_date'])
    rid = cat[cat.variable.str.contains('ridging')].copy()
    rid['key'] = rid.start_date.dt.strftime('%Y%m%d')
    anyk = cat.copy(); anyk['key'] = anyk.start_date.dt.strftime('%Y%m%d')
    meta = rid.set_index('key')[['peak_sanom', 'duration_days', 'start_date', 'end_date']]
    meta['month'] = rid.set_index('key').start_date.dt.month

    def window_for(case):
        s = str(case)
        if s in CASE_2026: return pd.Timestamp(CASE_2026[s][0]), pd.Timestamp(CASE_2026[s][1])
        m = rid[rid.key == s]
        if len(m) == 0: m = anyk[anyk.key == s]
        if len(m): r = m.iloc[0]; return r.start_date, r.end_date
        d = pd.Timestamp(f'{s[:4]}-{s[4:6]}-{s[6:8]}'); return d, d + pd.Timedelta(days=7)

    return summ.case.unique(), targets, meta, window_for


def build_series():
    """Per-year daily box-mean SST series + IVT-weighted source-SST series."""
    box_series = {b: [] for b in BOXES}; ivt_series = []
    bsel = lambda da, box: da.sel(latitude=slice(box['lat'][1], box['lat'][0]),
                                  longitude=slice(box['lon'][0], box['lon'][1]))
    for y in FIT_YEARS + [2026]:
        ds = xr.open_dataset(DD / f'upstream_pacific_{y}.nc', engine='netcdf4')
        sst = ds['sst']; t = pd.to_datetime(ds.time.values)
        for b, box in BOXES.items():
            sub = bsel(sst, box); w = np.cos(np.deg2rad(sub.latitude))
            box_series[b].append(pd.Series(sub.weighted(w).mean(('latitude', 'longitude')).values, index=t))
        ivt = np.sqrt(ds['viwve']**2 + ds['viwvn']**2)
        ss, iw = bsel(sst, IVT_REGION), bsel(ivt, IVT_REGION)
        num = (ss * iw).sum(('latitude', 'longitude')); den = iw.sum(('latitude', 'longitude'))
        ivt_series.append(pd.Series((num / den).values, index=t)); ds.close()
    return box_series, ivt_series


def window_means(series_list, cases, window_for):
    """Fit 1990-2025 clim+trend on a box-mean daily series; return per-episode
    detrended degC, sanom, and raw (trend-in) degC averaged over each window."""
    full = pd.concat(series_list).sort_index(); full = full[full.index.month.isin([1, 2, 3, 4])]
    fit = full[full.index.year.isin(FIT_YEARS)]
    _, diag = lib.standardize_with_trend(fit.index, fit.values, window=CLIM_WINDOW, verbose=False)
    cm0 = lib.climatology_dict(fit.index, fit.values, window=CLIM_WINDOW, compute_std=False)
    out = {}
    for case in cases:
        s0, s1 = window_for(case)
        wd = pd.DatetimeIndex([d for d in pd.date_range(s0, s1, freq='D') if d in full.index])
        if len(wd) == 0: out[case] = (np.nan, np.nan, np.nan); continue
        v = full.loc[wd].values
        cmean = lib.lookup_climatology(wd, diag['clim_mean_dict'])
        cstd = lib.lookup_climatology(wd, diag['clim_std_dict'])
        trend = diag['trend']['intercept'] + diag['trend']['slope'] * wd.year.values
        anom = v - trend - cmean                       # detrended degC
        raw = v - lib.lookup_climatology(wd, cm0)       # trend-in degC
        out[case] = (np.nanmean(anom), np.nanmean(anom / cstd), np.nanmean(raw))
    return out


def partial_spearman(y, x, controls):
    R = rankdata; C = np.column_stack([np.ones(len(y))] + [R(c) for c in controls])
    ry = R(y) - C @ np.linalg.lstsq(C, R(y), rcond=None)[0]
    rx = R(x) - C @ np.linalg.lstsq(C, R(x), rcond=None)[0]
    return pearsonr(rx, ry)


def main():
    cases, targets, meta, window_for = load_targets_and_windows()
    box_series, ivt_series = build_series()
    res = {b: window_means(box_series[b], cases, window_for) for b in BOXES}
    res['ivt_weighted'] = window_means(ivt_series, cases, window_for)

    rows = []
    for case in cases:
        if case not in targets.index: continue
        r = dict(case=case)
        for m in targets.columns: r[m] = targets.loc[case, m]
        for b in list(BOXES) + ['ivt_weighted']:
            r[f'{b}_degC'], r[f'{b}_sanom'], r[f'{b}_raw'] = res[b][case]
        rows.append(r)
    df = pd.DataFrame(rows).set_index('case')
    df = df.join(meta[['peak_sanom', 'duration_days', 'month']])
    hist = df.drop(index=[c for c in CASE_2026 if c in df.index])

    print('=' * 80)
    print('EULERIAN SOURCE-SST vs 400hPa inflow heating   (n_historical =', len(hist), ')')
    print('=' * 80)
    print(f'{"heating metric":>13s} {"footprint":>13s} {"unit":>6s}   rho      p')
    for tm in targets.columns:
        for b in list(BOXES) + ['ivt_weighted']:
            for unit in ['degC', 'sanom', 'raw']:
                x = hist[f'{b}_{unit}'].values; yv = hist[tm].values
                ok = np.isfinite(x) & np.isfinite(yv); rho, p = spearmanr(x[ok], yv[ok])
                flag = ' *' if p < 0.05 else ''
                print(f'{tm:>13s} {b:>13s} {unit:>6s}  {rho:+.3f}  {p:.3f} (n={ok.sum()}){flag}')
        print()

    # partial-correlation stress test on the one nominally-significant cell
    print('-' * 80); print('Partial-correlation stress test: allseed_mean ~ subtrop_EC_degC')
    hh = hist.dropna(subset=['allseed_mean', 'subtrop_EC_degC', 'peak_sanom', 'duration_days', 'month'])
    y, x = hh.allseed_mean.values, hh.subtrop_EC_degC.values
    print(f'  raw                      rho={spearmanr(x, y)[0]:+.3f} p={spearmanr(x, y)[1]:.3f} (n={len(hh)})')
    for nm, cs in [('ctrl peak_sanom', [hh.peak_sanom.values]),
                   ('ctrl duration', [hh.duration_days.values]),
                   ('ctrl month', [hh.month.values]),
                   ('ctrl peak+dur+month', [hh.peak_sanom.values, hh.duration_days.values, hh.month.values])]:
        r, p = partial_spearman(y, x, cs); print(f'  {nm:<22s} r={r:+.3f} p={p:.3f}')

    print('-' * 80); print('Case-study placement (subtrop_EC detrended degC):')
    for case, lab in [('march_day5', 'March 2026'), ('latefeb_day5', 'Late Feb 2026')]:
        if case in df.index:
            v, h = df.loc[case, 'subtrop_EC_degC'], df.loc[case, 'wcb_median']
            pct = percentileofscore(hist.subtrop_EC_degC.dropna(), v)
            hp = percentileofscore(hist.wcb_median.dropna(), h)
            print(f'  {lab:>14s}: source-SST {v:+.2f}degC ({pct:.0f}pct) | wcb-med heating {h:+.1f}K ({hp:.0f}pct)')

    df.to_csv(OUT / 'eulerian_source_sst_n48.csv')
    print(f'\nsaved -> {OUT / "eulerian_source_sst_n48.csv"}')

    # ---- figure: two panels, reviewer-conditioned (null) vs all-parcel (modest +) ----
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    for ax, tm, title in [(axes[0], 'wcb_median', 'Greatest-ascent (WCB) parcels\n(the reviewer\'s conditioning)'),
                          (axes[1], 'allseed_mean', 'All parcels (mean)')]:
        x = hist.subtrop_EC_degC.values; yv = hist[tm].values
        ok = np.isfinite(x) & np.isfinite(yv); rho, p = spearmanr(x[ok], yv[ok])
        ax.scatter(x[ok], yv[ok], s=34, c='#4a6fa5', edgecolor='w', linewidth=0.5, label='48 episodes', zorder=3)
        for case, col, lab in [('march_day5', '#c0392b', 'March 2026'), ('latefeb_day5', '#7f8c8d', 'Late Feb 2026')]:
            if case in df.index and np.isfinite(df.loc[case, tm]):
                ax.scatter(df.loc[case, 'subtrop_EC_degC'], df.loc[case, tm], s=190,
                           marker='*', c=col, edgecolor='k', linewidth=0.7, label=lab, zorder=5)
        ax.axhline(0, color='0.7', lw=0.7); ax.axvline(0, color='0.7', lw=0.7)
        ax.set_xlabel('subtropical source-SST anomaly (detrended °C)')
        ax.set_ylabel(f'400 hPa inflow heating Δθ ({tm}, K)')
        ax.set_title(f'{title}\nSpearman ρ = {rho:+.2f}, p = {p:.2f} (n={ok.sum()})', fontsize=10)
        ax.legend(fontsize=8, loc='best')
    fig.suptitle('Does moisture-source SST predict ridge-inflow heating across 48 episodes? '
                 '(actual SST, not latitude proxy)', fontsize=11.5, y=1.02)
    fig.tight_layout()
    fig.savefig(OUT / 'eulerian_source_sst_n48.png', dpi=150, bbox_inches='tight')
    print(f'saved -> {OUT / "eulerian_source_sst_n48.png"}')


if __name__ == '__main__':
    main()
