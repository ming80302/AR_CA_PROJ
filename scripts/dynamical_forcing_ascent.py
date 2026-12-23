#!/usr/bin/env python3
"""
Does UPSTREAM DYNAMICAL FORCING predict the kinematic ascent fraction (and hence the
ridge-inflow heating) across the 48 ridge episodes?

Motivation
----------
The SST closing tests concluded ridge heating is "rate-limited by dynamically-forced
ascent, not moisture supply" -- but that was an argument by *elimination* (SST is cold
in the ascent-gating box, so the ascent must be dynamically forced), with no positive
dynamical diagnostic. rev2 asked us to demonstrate it: regress the kinematic ascent
fraction frac_asc (clean, Delta-theta-independent; kinematic_entry_n48_split.csv) on
upstream circulation predictors, and see whether a dynamical forcing predicts the ascent
that SST does not -- reconnecting the SST thread to H2's trough-ridge/jet dynamics.

Predictors (per episode, over the episode window, detrended anomalies via the project's
standardize_with_trend convention, from upstream_pacific_<year>.nc: z300,u300,v300):
  corr_div300   : mean 300 hPa horizontal divergence over the ascent corridor
                  (15-32 N, 200-240 E). Upper-level divergence == forced ascent below by
                  mass continuity -- the most direct QG forced-ascent diagnostic here.
  jet_umax      : max u300 over the upstream jet band (20-42 N, 190-238 E) -- jet strength.
  trough_z300   : min z300 over the upstream trough box (25-52 N, 185-228 E) -- trough depth
                  (more negative anomaly = deeper trough).
Plus the already-computed deepest sub-20 N trough latitude (trough_2d_population.csv;
only 19/48 have a sub-20 N feature) and origin_minlat (how deep the inflow reaches).

Targets:
  frac_asc      : kinematic ascent fraction (kinematic_entry_n48_episode_means.csv)
  allseed_mean  : 400 hPa ridge-inflow heating (population_trajectory_summary_n48.csv)

Reports Spearman(predictor, frac_asc) and (predictor, heating); the mediation
predictor -> frac_asc -> heating (direct effect net of frac_asc); March 2026 placement;
and a multi-panel figure.

Outputs (research_review/):
  dynamical_forcing_ascent_n48.csv
  dynamical_forcing_ascent_n48.png
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, rankdata, pearsonr, percentileofscore
warnings.filterwarnings('ignore')

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / 'scripts'))
import ca_blocking_lib as lib
from eulerian_source_sst import load_targets_and_windows, partial_spearman

DD = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
OUT = REPO / 'research_review'
FIT_YEARS = list(range(1990, 2026)); CLIM_WINDOW = 5
A_EARTH = 6371000.0

CORRIDOR = dict(lat=(15, 32), lon=(200, 240))   # subtropical ascent corridor
JET_BOX  = dict(lat=(20, 42), lon=(190, 238))
TROUGH_BOX = dict(lat=(25, 52), lon=(185, 228))


def _sel(da, box):
    """Latitude may be ascending or descending; handle both."""
    s = da.sel(latitude=slice(box['lat'][1], box['lat'][0]), longitude=slice(*box['lon']))
    if s.latitude.size == 0:
        s = da.sel(latitude=slice(box['lat'][0], box['lat'][1]), longitude=slice(*box['lon']))
    return s


def box_divergence(u, v, box):
    """Area-weighted mean 300 hPa divergence (1/s) over a box, per time step.
    div = 1/(a cos phi) [ d u / d lambda + d(v cos phi)/d phi ]."""
    us = _sel(u, box).transpose('time', 'latitude', 'longitude')
    vs = _sel(v, box).transpose('time', 'latitude', 'longitude')
    lat = np.deg2rad(us.latitude.values); lon = np.deg2rad(us.longitude.values)
    cosphi = np.cos(lat)[None, :, None]
    dudlon = np.gradient(us.values, lon, axis=2)
    dvcos = np.gradient(vs.values * np.cos(lat)[None, :, None], lat, axis=1)
    div = (dudlon + dvcos) / (A_EARTH * cosphi)        # (time,lat,lon), 1/s
    w = np.cos(lat)[None, :, None] * np.ones_like(div)
    return pd.Series(np.nansum(div * w, axis=(1, 2)) / np.nansum(w, axis=(1, 2)),
                     index=pd.to_datetime(us.time.values))


def build_series():
    """Daily scalar series per predictor, concatenated across years."""
    out = {k: [] for k in ['corr_div300', 'jet_umax', 'trough_z300']}
    for y in FIT_YEARS + [2026]:
        f = DD / f'upstream_pacific_{y}.nc'
        if not f.exists():
            print('missing', f.name); continue
        ds = xr.open_dataset(f, engine='netcdf4')
        t = pd.to_datetime(ds.time.values)
        out['corr_div300'].append(box_divergence(ds['u300'], ds['v300'], CORRIDOR))
        out['jet_umax'].append(pd.Series(_sel(ds['u300'], JET_BOX).max(('latitude', 'longitude')).values, index=t))
        out['trough_z300'].append(pd.Series(_sel(ds['z300'], TROUGH_BOX).min(('latitude', 'longitude')).values, index=t))
        ds.close()
    return out


def window_anoms(series_list, cases, window_for):
    full = pd.concat(series_list).sort_index(); full = full[full.index.month.isin([1, 2, 3, 4])]
    fit = full[full.index.year.isin(FIT_YEARS)]
    _, diag = lib.standardize_with_trend(fit.index, fit.values, window=CLIM_WINDOW, verbose=False)
    out = {}
    for case in cases:
        s0, s1 = window_for(case)
        wd = pd.DatetimeIndex([d for d in pd.date_range(s0, s1, freq='D') if d in full.index])
        if len(wd) == 0:
            out[case] = np.nan; continue
        v = full.loc[wd].values
        cmean = lib.lookup_climatology(wd, diag['clim_mean_dict'])
        trend = diag['trend']['intercept'] + diag['trend']['slope'] * wd.year.values
        out[case] = float(np.nanmean(v - trend - cmean))
    return out


def main():
    cases, targets, meta, window_for = load_targets_and_windows()
    series = build_series()
    anoms = {k: window_anoms(series[k], cases, window_for) for k in series}

    em = pd.read_csv(OUT / 'kinematic_entry_n48_episode_means.csv', dtype={'case': str}).set_index('case')
    tr = pd.read_csv(OUT / 'trough_2d_population.csv')
    tr['case'] = tr.label.astype(str); tr = tr.set_index('case')

    rows = []
    for case in cases:
        if case not in targets.index:
            continue
        r = dict(case=str(case), allseed_mean=targets.loc[case, 'allseed_mean'],
                 wcb_median=targets.loc[case, 'wcb_median'])
        for k in series:
            r[k] = anoms[k][case]
        r['frac_asc'] = em.frac_asc.get(str(case), np.nan)
        r['origin_minlat'] = em.origin_minlat.get(str(case), np.nan)
        r['sub20N_lat'] = tr.deepest_sub20N_lat.get(str(case), np.nan)
        rows.append(r)
    df = pd.DataFrame(rows).set_index('case')
    hist = df.drop(index=[c for c in ['march_day5', 'latefeb_day5'] if c in df.index])

    PREDS = ['corr_div300', 'jet_umax', 'trough_z300', 'sub20N_lat', 'origin_minlat']
    print('=' * 84)
    print('UPSTREAM DYNAMICAL FORCING -> kinematic ascent (frac_asc) -> heating   n_hist =', len(hist))
    print('=' * 84)
    print(f'{"predictor":>14s} {"->frac_asc":>22s}   {"->heating(allseed)":>22s}')
    for p in PREDS:
        rs = {}
        for tgt in ['frac_asc', 'allseed_mean']:
            m = hist[[p, tgt]].dropna(); rho, pv = spearmanr(m[p], m[tgt]); rs[tgt] = (rho, pv, len(m))
        f = rs['frac_asc']; h = rs['allseed_mean']
        print(f'{p:>14s}  rho={f[0]:+.3f} p={f[1]:.3f} n={f[2]:<3d}   rho={h[0]:+.3f} p={h[1]:.3f} n={h[2]}'
              + ('  *asc' if f[1] < 0.05 else ''))

    # mediation for the strongest frac_asc predictor(s)
    print('\n' + '-' * 84)
    print('MEDIATION  predictor -> frac_asc -> heating   (does forcing act THROUGH ascent?)')
    for p in PREDS:
        m = hist[[p, 'frac_asc', 'allseed_mean']].dropna()
        if len(m) < 10:
            print(f'  {p:>14s}: n={len(m)} too few'); continue
        tot = spearmanr(m[p], m.allseed_mean)
        a = spearmanr(m[p], m.frac_asc)
        dirr, pdir = partial_spearman(m.allseed_mean.values, m[p].values, [m.frac_asc.values])
        print(f'  {p:>14s}: a(->frac_asc)={a[0]:+.3f}(p{a[1]:.3f})  c(->heat)={tot[0]:+.3f}(p{tot[1]:.3f})  '
              f"c'(|frac_asc)={dirr:+.3f}(p{pdir:.3f})  n={len(m)}")

    # frac_asc -> heating anchor
    m = hist[['frac_asc', 'allseed_mean']].dropna()
    print(f'\n  [anchor] frac_asc -> heating: rho={spearmanr(m.frac_asc, m.allseed_mean)[0]:+.3f} '
          f'p={spearmanr(m.frac_asc, m.allseed_mean)[1]:.3f} (n={len(m)})')

    print('\n' + '-' * 84); print('March 2026 placement (predictor percentile among 48 hist):')
    for p in PREDS:
        if 'march_day5' in df.index and np.isfinite(df.loc['march_day5', p]):
            v = df.loc['march_day5', p]; base = hist[p].dropna()
            print(f'  {p:>14s}: {v:+.3e}  ({percentileofscore(base, v):.0f}pct)')

    df.to_csv(OUT / 'dynamical_forcing_ascent_n48.csv')
    print(f'\nsaved -> {OUT / "dynamical_forcing_ascent_n48.csv"}')

    # ---- figure: forcing -> ascent (top) and forcing -> heating (bottom) ----
    panel_preds = ['corr_div300', 'trough_z300', 'sub20N_lat']
    labs = {'corr_div300': 'corridor 300 hPa divergence anom (1/s)',
            'trough_z300': 'upstream trough depth: Z300 min anom (m)',
            'sub20N_lat': 'deepest sub-20 N trough latitude (°N)'}
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.4))
    for j, p in enumerate(panel_preds):
        for i, tgt, ylab in [(0, 'frac_asc', 'kinematic ascent fraction frac_asc'),
                             (1, 'allseed_mean', '400 hPa inflow heating Δθ (K)')]:
            ax = axes[i, j]; m = hist[[p, tgt]].dropna()
            rho, pv = spearmanr(m[p], m[tgt])
            ax.scatter(m[p], m[tgt], s=30, c='#4a6fa5', edgecolor='w', lw=0.4, zorder=3)
            if 'march_day5' in df.index and np.isfinite(df.loc['march_day5', p]) and np.isfinite(df.loc['march_day5', tgt]):
                ax.scatter(df.loc['march_day5', p], df.loc['march_day5', tgt], s=220, marker='*',
                           c='#c0392b', edgecolor='k', lw=0.7, zorder=5, label='March 2026')
            ax.axhline(0, color='0.85', lw=0.6); ax.axvline(0, color='0.85', lw=0.6)
            ax.set_xlabel(labs[p], fontsize=8.5); ax.set_ylabel(ylab, fontsize=8.5)
            ax.set_title(f'ρ = {rho:+.2f}, p = {pv:.3f} (n={len(m)})', fontsize=9.5)
            if i == 0 and j == 2:
                ax.legend(fontsize=8, loc='best')
    fig.suptitle('Upstream dynamical forcing → kinematic ascent fraction (top) and ridge heating (bottom), 48 episodes\n'
                 'positive test of "dynamically-forced ascent" — reconnecting the SST thread to H2 trough/jet dynamics',
                 fontsize=11, y=1.0)
    fig.tight_layout()
    fig.savefig(OUT / 'dynamical_forcing_ascent_n48.png', dpi=150, bbox_inches='tight')
    print(f'saved -> {OUT / "dynamical_forcing_ascent_n48.png"}')


if __name__ == '__main__':
    main()
