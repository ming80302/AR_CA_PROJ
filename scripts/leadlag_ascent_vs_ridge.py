#!/usr/bin/env python
"""
H2 item 3 -- lead-lag of upstream ASCENT vs CA RIDGE amplitude: the decisive
cause-vs-consequence test the report flags as its deepest open gap. Does the diabatic
ascent/heating LEAD the ridge amplification (-> warming helps BUILD the ridge) or does
the ridge LEAD the ascent (-> a strong ridge organizes ascent on its own upstream
flank, so the warming is a CONSEQUENCE, not a cause)?

WHY EULERIAN (and why that is a feature, not a shortcut). The population back-
trajectories end AT ridge arrival, so in-ridge residence -- where cause-vs-consequence
is actually decided -- is never sampled. This script instead cross-correlates two
Eulerian area-mean time series over the ridge BUILD-UP window, so it directly observes
the build-up the trajectories miss:

  R(t) = CA ridge amplitude      = cos-weighted area-mean Z500 over the ridge box
                                   (z500_t700_ca_<year>.nc, daily)
  A(t) = upstream ascent         = cos-weighted area-mean (-omega) at 400 hPa over the
                                   tropical inflow corridor (trajectory_fields_*.nc)

Each series is z-scored within the window; the lagged cross-correlation is
  CCF(k) = corr( A(t), R(t+k) ),   k in days, k>0 == ASCENT LEADS RIDGE.

SIGNIFICANCE (the thing that makes or breaks a lead-lag): both series are strongly
autocorrelated (red), so a raw CCF peak is not evidence of anything. The null is
EBISUZAKI phase randomization -- surrogates of A with the SAME power spectrum (hence
same autocorrelation) but randomized phases -- against which the observed peak |CCF|
and its lag are tested. This asks: is the observed lead-lag structure stronger than
what two series with these autocorrelations produce by chance?

VERDICT:
  peak at k>0, significant  -> ascent LEADS ridge        -> cause-CONSISTENT
  peak at k<0, significant  -> ridge LEADS ascent        -> consequence-CONSISTENT
  peak near k=0 or n.s.     -> simultaneous / ambiguous  -> does not separate them

CAVEATS to carry into any conclusion:
  - n=1 event; daily cadence limits lag resolution to 1 day (the ridge builds over
    ~5-10 d, so day-scale lead/lag is resolvable but sub-daily is not).
  - lead-lag establishes PRECEDENCE, not mechanism; "ascent leads" is necessary-not-
    sufficient for causation.
  - corridor/ridge box definitions are choices -- rerun with --corridor/--ridge-box
    perturbed as a sensitivity.
  - Z500 area-mean (not anomaly) is used; a slow climatological drift over a ~25-day
    window is negligible vs the build-up, and within-window z-scoring removes the mean.

Usage (login-safe: reads only a 400-hPa corridor hyperslab + a tiny daily CA file):
  python leadlag_ascent_vs_ridge.py                       # March 2026 defaults
  python leadlag_ascent_vs_ridge.py --onset 2026-03-11 --win-before 15 --win-after 10
Outputs research_review/leadlag_ascent_vs_ridge_march2026.csv (+ .png) and a verdict.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

SCRIPT_DIR = Path(__file__).resolve().parent
OUT_DIR = SCRIPT_DIR.parent / 'research_review'
DATA_DIR = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
FETCH_LEVELS = [1000.0, 925.0, 850.0, 700.0, 600.0, 500.0, 400.0, 300.0, 250.0, 200.0, 150.0]

# CA ridge box (matches the trajectory seeding box) and the tropical inflow corridor
# the March trajectories traced (~8-24N, 200-241E off Mexico/Central America).
RIDGE_BOX = dict(lat=(32.0, 42.5), lon=(235.0, 246.0))
CORRIDOR = dict(lat=(10.0, 25.0), lon=(200.0, 241.0))
ASCENT_LEVEL = 400.0


def cos_area_mean(da):
    """cos(lat)-weighted mean over latitude/longitude."""
    w = np.cos(np.deg2rad(da.latitude))
    return da.weighted(w).mean(('latitude', 'longitude'))


def _latslice(da, lo, hi):
    return slice(hi, lo) if float(da.latitude[0]) > float(da.latitude[-1]) else slice(lo, hi)


def ridge_series(onset, start, end):
    """Daily cos-weighted area-mean Z500 over the ridge box, over [start, end]."""
    yrs = sorted({start.year, end.year})
    ds = xr.open_mfdataset([DATA_DIR / f'z500_t700_ca_{y}.nc' for y in yrs],
                           combine='by_coords', engine='netcdf4')
    z = ds['z500'].sel(latitude=_latslice(ds['z500'], *RIDGE_BOX['lat']),
                       longitude=slice(*RIDGE_BOX['lon']), time=slice(start, end))
    r = cos_area_mean(z).load().to_series()
    return r.resample('1D').mean()


def ascent_series(start, end):
    """Daily mean cos-weighted area-mean (-omega) at 400 hPa over the inflow corridor."""
    ds = xr.open_dataset(DATA_DIR / 'trajectory_fields_202602-202604.nc', engine='netcdf4')
    ds = ds.assign_coords(level=FETCH_LEVELS)
    w = ds['w'].sel(level=ASCENT_LEVEL,
                    latitude=_latslice(ds['w'], *CORRIDOR['lat']),
                    longitude=slice(*CORRIDOR['lon']), time=slice(start, end))
    a = (-cos_area_mean(w)).load().to_series()   # -omega: positive = ascent
    return a.resample('1D').mean()


def zscore(x):
    return (x - np.nanmean(x)) / np.nanstd(x)


def ccf(a, r, max_lag):
    """Cross-correlation corr(a[t], r[t+k]) for k in -max_lag..max_lag. k>0 = a leads r."""
    lags = range(-max_lag, max_lag + 1)
    out = {}
    for k in lags:
        if k >= 0:
            x, y = a[:len(a) - k], r[k:]
        else:
            x, y = a[-k:], r[:len(r) + k]
        out[k] = np.corrcoef(x, y)[0, 1] if len(x) > 2 else np.nan
    return pd.Series(out)


def ebisuzaki_surrogate(x, rng):
    """Phase-randomized surrogate with the same power spectrum (same autocorrelation)."""
    n = len(x)
    f = np.fft.rfft(x)
    amp = np.abs(f)
    phases = rng.uniform(0, 2 * np.pi, size=len(f))
    phases[0] = 0.0
    if n % 2 == 0:
        phases[-1] = 0.0
    surr = np.fft.irfft(amp * np.exp(1j * phases), n=n)
    return (surr - surr.mean()) / surr.std()


def run(onset, win_before, win_after, max_lag, trust_lag, nsurr, seed):
    onset = pd.Timestamp(onset)
    start = onset - pd.Timedelta(days=win_before)
    end = onset + pd.Timedelta(days=win_after)
    print(f'window {start.date()}..{end.date()} (onset {onset.date()}); '
          f'ridge box {RIDGE_BOX}; corridor {CORRIDOR}; ascent {ASCENT_LEVEL} hPa', flush=True)

    R = ridge_series(onset, start, end)
    A = ascent_series(start, end)
    df = pd.DataFrame({'ascent': A, 'ridge': R}).dropna()
    df['ascent_z'] = zscore(df['ascent'].values)
    df['ridge_z'] = zscore(df['ridge'].values)
    print(f'aligned daily points: n={len(df)}', flush=True)

    a_z, r_z = df['ascent_z'].values, df['ridge_z'].values
    c = ccf(a_z, r_z, max_lag)

    # The build-up cause-vs-consequence question lives at SHORT lag, where overlap is
    # large. At |lag| approaching max_lag only a handful of edge points overlap, which
    # manufactures spurious large correlations (and those reflect the ANTECEDENT regime,
    # not the ridge build-up). So the verdict is taken over a TRUST window |lag|<=trust_lag;
    # the full CCF is still printed so the long-lag lobes are visible.
    trust = c.loc[-trust_lag:trust_lag]
    peak_lag = int(trust.abs().idxmax())
    peak_val = float(trust.loc[peak_lag])

    # Ebisuzaki phase-randomized null: max|CCF| within the SAME trust window
    rng = np.random.default_rng(seed)
    null_peaks = np.empty(nsurr)
    for i in range(nsurr):
        a_s = ebisuzaki_surrogate(a_z, rng)
        cs = ccf(a_s, r_z, max_lag).loc[-trust_lag:trust_lag]
        null_peaks[i] = cs.abs().max()
    p_peak = float((null_peaks >= abs(peak_val)).mean())
    long_lag = c.loc[[k for k in c.index if abs(k) > trust_lag]]

    OUT_DIR.mkdir(exist_ok=True)
    c.rename('ccf').to_csv(OUT_DIR / 'leadlag_ascent_vs_ridge_march2026.csv')

    print('\n==== cross-correlation CCF(k)=corr(ascent[t], ridge[t+k]); k>0 = ascent leads ====')
    print(c.round(3).to_string())
    print('\n==== VERDICT (build-up window |lag|<=%d d) ====' % trust_lag)
    direction = ('ascent LEADS ridge (cause-consistent)' if peak_lag > 0 else
                 'ridge LEADS ascent (consequence-consistent)' if peak_lag < 0 else
                 'simultaneous (does not separate cause from consequence)')
    print(f'peak |CCF| within trust window at lag {peak_lag:+d} d, r={peak_val:+.3f}; '
          f'Ebisuzaki phase-randomized p(max|CCF|>=obs)={p_peak:.3f} (n={len(df)}, {nsurr} surrogates).')
    print(f'-> {direction}; {"SIGNIFICANT" if p_peak < 0.05 else "NOT significant"} vs the '
          'autocorrelation-preserving null.')
    if len(long_lag) and long_lag.abs().max() > abs(peak_val):
        kk = int(long_lag.abs().idxmax())
        print(f'   (A larger-magnitude lobe exists at lag {kk:+d} d, r={float(long_lag.loc[kk]):+.3f}, '
              'but only a few edge points overlap there -- it reflects the ANTECEDENT regime, '
              'not the ridge build-up, and is NOT the cause-vs-consequence signal.)')
    print('   NOTE: precedence, not mechanism; n=1 event, daily cadence; rerun with perturbed '
          'boxes/--trust-lag as sensitivity, and extend across the 48-episode population to test '
          'whether the lead-lag SIGN generalizes.')
    _plot(df, c, peak_lag, onset)
    return 0


def _plot(df, c, peak_lag, onset):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))
    ax1.plot(df.index, df['ascent_z'], label='upstream ascent (-omega@400)', color='#2a78d6')
    ax1.plot(df.index, df['ridge_z'], label='CA ridge Z500', color='#eb6834')
    ax1.axvline(onset, color='gray', ls='--', lw=1, label='onset')
    ax1.set(title='standardized series (build-up window)', ylabel='z-score')
    ax1.legend(fontsize=8); ax1.tick_params(axis='x', rotation=30)
    ax2.axhline(0, color='k', lw=0.5); ax2.axvline(0, color='gray', lw=0.5)
    ax2.plot(c.index, c.values, marker='o', ms=3, color='#444')
    ax2.plot(peak_lag, c.loc[peak_lag], marker='*', ms=16, color='crimson')
    ax2.set(title='CCF: k>0 = ascent leads ridge', xlabel='lag k (days)', ylabel='corr')
    fig.tight_layout()
    fig.savefig(OUT_DIR / 'leadlag_ascent_vs_ridge_march2026.png', dpi=130)
    print(f'figure -> {OUT_DIR / "leadlag_ascent_vs_ridge_march2026.png"}')


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--onset', default='2026-03-11', help='CA ridge onset date')
    ap.add_argument('--win-before', type=int, default=15)
    ap.add_argument('--win-after', type=int, default=10)
    ap.add_argument('--max-lag', type=int, default=10, help='max lead-lag in days (full CCF shown)')
    ap.add_argument('--trust-lag', type=int, default=5,
                    help='verdict is taken within |lag|<=this (adequate-overlap build-up window)')
    ap.add_argument('--nsurr', type=int, default=2000, help='phase-randomized surrogates')
    ap.add_argument('--seed', type=int, default=42)
    args = ap.parse_args()
    return run(args.onset, args.win_before, args.win_after, args.max_lag, args.trust_lag,
               args.nsurr, args.seed)


if __name__ == '__main__':
    raise SystemExit(main())
