#!/usr/bin/env python
"""
H2 item 3 POPULATION extension -- does the ascent-vs-ridge lead-lag SIGN generalize
beyond March? The single-event test (leadlag_ascent_vs_ridge.py) found March's ascent
leads the ridge by ~2 d (cause-consistent sign) but NOT significantly at n=1. The
decisive question is whether, across the 48 historical Z500 ridging episodes, upstream
ascent SYSTEMATICALLY leads (cause-consistent) or lags (consequence-consistent) the
ridge.

For each episode it builds the same two daily series as the single-event script, over
that episode's [onset-7, onset+5] window:
  R(t) = cos-weighted area-mean Z500 over the CA ridge box (z500_t700_ca_<yr>.nc)
  A(t) = cos-weighted area-mean (-omega) at 400 hPa over the inflow corridor
         (analog_trajectory_fields_<label>.nc -- the per-episode omega fields already
          on disk from the population trajectory fetch)
and the lagged cross-correlation CCF(k)=corr(A[t], R[t+k]), k>0 == ascent leads.

POPULATION STATISTICS (episodes are the resampling unit -> no seed/day pseudoreplication):
  - population-MEAN CCF(k) across the 48 episodes, with an EPISODE-bootstrap 90% CI
    (resample episodes with replacement); the lag of its peak and whether that peak's
    CI excludes zero is the headline generalization test;
  - a SIGN TEST: among episodes, how many have their short-lag CCF peak at k>0 (ascent
    leads) vs k<0 (ridge leads); binomial p vs 50/50.

VERDICT:
  mean-CCF peaks at k>0 with CI>0, and sign test skews to ascent-leads
                                        -> cause-CONSISTENT, and it GENERALIZES
  mean-CCF peaks at k<0                  -> consequence-consistent across the population
  mean-CCF ~0 / CI spans 0 / sign ~50-50 -> lead-lag does NOT resolve cause vs consequence

CAVEATS:
  - per-episode windows are only ~12 daily points (the omega files span onset-7..+5),
    so PER-EPISODE lead-lag is low-power; the population aggregate is where power lives.
  - the inflow corridor is fixed (the March sector, upstream-SW of CA) for a consistent
    cross-episode definition; a per-episode upstream corridor is a refinement.
  - daily cadence; precedence not mechanism (see single-event script header).

Usage (login-safe: per-episode omega hyperslab + tiny daily Z500):
  python leadlag_population.py                         # 48 episodes, trust-lag 3
  python leadlag_population.py --trust-lag 4 --nboot 5000
Outputs research_review/leadlag_population.csv (per-episode) + _meanccf.csv + .png.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.stats import binomtest

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import leadlag_ascent_vs_ridge as LL  # reuse cos_area_mean, ccf, zscore, _latslice, boxes  # noqa: E402

OUT_DIR = SCRIPT_DIR.parent / 'research_review'
DATA_DIR = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
CATALOG = DATA_DIR / 'ca_z500_t700_events_1990-2025_detrended_mindur5.csv'
FETCH_LEVELS = LL.FETCH_LEVELS


def episode_series(label, onset):
    """Daily (ascent A, ridge R) over [onset-7, onset+5] for one historical episode."""
    onset = pd.Timestamp(onset)
    start, end = onset - pd.Timedelta(days=7), onset + pd.Timedelta(days=5)
    # ridge Z500 (daily). Open ALL years the [start,end] window spans (a Jan-onset
    # episode's start-7d falls in the prior December). NOTE: this is more correct than
    # a single-year open, but it does NOT recover the 3 Jan-early-onset episodes behind
    # the "45/48" -- z500_t700_ca_<yr>.nc covers Jan-Apr ONLY, so their December
    # pre-onset days are absent from the files entirely and they fail the length guard.
    # So "45/48" is a DATA-COVERAGE limit (no December in these files), not a
    # quality cut and not a single-year-open bug; the null is unchanged either way.
    zyears = sorted({start.year, end.year})
    zfiles = [DATA_DIR / f'z500_t700_ca_{y}.nc' for y in zyears]
    zds = (xr.open_mfdataset(zfiles, combine='by_coords', engine='netcdf4')
           if len(zfiles) > 1 else xr.open_dataset(zfiles[0], engine='netcdf4'))
    z = zds['z500'].sel(latitude=LL._latslice(zds['z500'], *LL.RIDGE_BOX['lat']),
                        longitude=slice(*LL.RIDGE_BOX['lon']), time=slice(start, end))
    R = LL.cos_area_mean(z).load().to_series().resample('1D').mean()
    # ascent -omega@400 corridor (from the per-episode field file)
    af = DATA_DIR / f'analog_trajectory_fields_{label}.nc'
    ads = xr.open_dataset(af, engine='netcdf4')
    # the per-episode field files store level either as hPa values or 0..10 index;
    # assign_coords(FETCH_LEVELS) only maps correctly if there are exactly 11 levels
    # in the FETCH order -- assert before overwriting, so a mismatched file fails loud.
    assert ads.sizes['level'] == len(FETCH_LEVELS), f'{af.name}: {ads.sizes["level"]} levels, expected {len(FETCH_LEVELS)}'
    ads = ads.assign_coords(level=FETCH_LEVELS)
    w = ads['w'].sel(level=LL.ASCENT_LEVEL,
                     latitude=LL._latslice(ads['w'], *LL.CORRIDOR['lat']),
                     longitude=slice(*LL.CORRIDOR['lon']), time=slice(start, end))
    A = (-LL.cos_area_mean(w)).load().to_series().resample('1D').mean()
    df = pd.DataFrame({'ascent': A, 'ridge': R}).dropna()
    return df


def run(trust_lag, max_lag, nboot, seed):
    cat = pd.read_csv(CATALOG)
    rid = cat[cat.variable == '500 hPa height (ridging)'].copy()
    rid['label'] = pd.to_datetime(rid.start_date).dt.strftime('%Y%m%d')

    lags = list(range(-max_lag, max_lag + 1))
    per_ep, ccf_rows = [], []
    for r in rid.itertuples():
        try:
            df = episode_series(r.label, r.start_date)
            if len(df) < 2 * trust_lag + 3:
                raise ValueError(f'only {len(df)} daily points')
            a_z, r_z = LL.zscore(df.ascent.values), LL.zscore(df.ridge.values)
            c = LL.ccf(a_z, r_z, max_lag)
            trust = c.loc[-trust_lag:trust_lag]
            peak_lag = int(trust.abs().idxmax())            # |corr| peak (for mean-CCF context)
            # [fixed 2026-12-21] Sign the lead-lag by the max POSITIVE correlation only --
            # the physical ascent<->ridge relationship. The old |corr|-peak conflated lag-sign
            # with correlation-sign: an episode whose trust-window peak is a NEGATIVE corr at
            # positive lag is "ascent leads a ridge DECREASE" (consequence-INconsistent), yet
            # was being counted as ascent-leads. Count only episodes with a positive peak.
            pos = trust[trust > 0]
            pos_lag = int(pos.idxmax()) if len(pos) else None
            per_ep.append(dict(label=r.label, n=len(df), peak_lag=peak_lag,
                               peak_r=round(float(trust.loc[peak_lag]), 3),
                               pos_lag=pos_lag,
                               pos_r=round(float(pos.max()), 3) if len(pos) else np.nan))
            ccf_rows.append(c.rename(r.label))
        except Exception as e:
            print(f'  skip {r.label}: {e}', flush=True)
    per = pd.DataFrame(per_ep)
    C = pd.concat(ccf_rows, axis=1)  # index=lag, cols=episode
    n_ep = C.shape[1]
    print(f'episodes used: {n_ep}/{len(rid)}', flush=True)

    # population-mean CCF + episode-bootstrap 90% CI
    mean_ccf = C.mean(axis=1)
    rng = np.random.default_rng(seed)
    boot = np.empty((nboot, len(lags)))
    cols = C.columns.to_numpy()
    for b in range(nboot):
        pick = rng.choice(cols, size=n_ep, replace=True)
        boot[b] = C[pick].mean(axis=1).reindex(lags).values
    lo, hi = np.nanpercentile(boot, [5, 95], axis=0)
    meanci = pd.DataFrame({'lag': lags, 'mean_ccf': mean_ccf.reindex(lags).values,
                           'ci_lo': lo, 'ci_hi': hi})

    # headline peak within trust window
    tw = meanci[meanci.lag.abs() <= trust_lag].reset_index(drop=True)
    pk = tw.iloc[tw.mean_ccf.abs().idxmax()]
    peak_lag, peak_val, ci_lo, ci_hi = int(pk.lag), pk.mean_ccf, pk.ci_lo, pk.ci_hi

    # sign test among episodes (short-lag peak sign)
    # Sign test on the POSITIVE-correlation lead-lag only (physical ascent<->ridge).
    # Episodes with no positive peak in the trust window, or a zero lag, are excluded,
    # and n is reported explicitly (so there is no "45 vs 43" ambiguity).
    sgn = per.dropna(subset=['pos_lag'])
    sgn = sgn[sgn.pos_lag != 0]
    n_lead = int((sgn.pos_lag > 0).sum())   # ascent leads a ridge INCREASE
    n_lag = int((sgn.pos_lag < 0).sum())    # ridge leads an ascent INCREASE
    n_sign = n_lead + n_lag
    sign_p = binomtest(n_lead, n_sign, 0.5).pvalue if n_sign else np.nan

    OUT_DIR.mkdir(exist_ok=True)
    per.to_csv(OUT_DIR / 'leadlag_population.csv', index=False)
    meanci.to_csv(OUT_DIR / 'leadlag_population_meanccf.csv', index=False)

    print('\n==== population-mean CCF (k>0 = ascent leads), episode-bootstrap 90% CI ====')
    print(meanci.round(3).to_string(index=False))
    print(f'\n==== VERDICT (n={n_ep} episodes, trust |lag|<={trust_lag}) ====')
    direction = ('ascent LEADS ridge (cause-consistent)' if peak_lag > 0 else
                 'ridge LEADS ascent (consequence-consistent)' if peak_lag < 0 else
                 'simultaneous')
    ci_excl0 = (ci_lo > 0) or (ci_hi < 0)
    print(f'population-mean CCF peaks at lag {peak_lag:+d} d, mean r={peak_val:+.3f} '
          f'(90% CI [{ci_lo:+.3f}, {ci_hi:+.3f}]) -> {direction}; '
          f'CI {"EXCLUDES" if ci_excl0 else "spans"} zero.')
    print(f'sign test (positive-corr lead-lag, n={n_sign} of {n_ep}): {n_lead} ascent-leads '
          f'vs {n_lag} ridge-leads (binomial p={sign_p:.3f} vs 50/50).')
    if peak_lag > 0 and ci_excl0:
        print('-> cause-consistent lead-lag GENERALIZES across the population.')
    elif ci_excl0 and peak_lag < 0:
        print('-> consequence-consistent across the population.')
    else:
        print('-> lead-lag does NOT resolve cause vs consequence at the population level.')
    print('   CAVEATS: ~12 daily pts/episode (low per-episode power); fixed March corridor; '
          'daily cadence; precedence not mechanism.')
    _plot(C, meanci, peak_lag)
    return 0


def _plot(C, meanci, peak_lag):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 5))
    for col in C.columns:
        ax.plot(C.index, C[col], color='0.8', lw=0.6, zorder=1)
    ax.fill_between(meanci.lag, meanci.ci_lo, meanci.ci_hi, color='#2a78d6', alpha=0.25,
                    label='episode-bootstrap 90% CI')
    ax.plot(meanci.lag, meanci.mean_ccf, color='#2a78d6', lw=2, label='population-mean CCF')
    ax.plot(peak_lag, meanci.set_index('lag').mean_ccf.loc[peak_lag], marker='*', ms=16,
            color='crimson', zorder=5)
    ax.axhline(0, color='k', lw=0.5); ax.axvline(0, color='gray', lw=0.5)
    ax.set(xlabel='lag k (days); k>0 = ascent leads ridge', ylabel='cross-correlation',
           title=f'Ascent-vs-ridge lead-lag across {C.shape[1]} episodes')
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT_DIR / 'leadlag_population.png', dpi=130)
    print(f'figure -> {OUT_DIR / "leadlag_population.png"}')


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--trust-lag', type=int, default=3, help='build-up window for the verdict')
    ap.add_argument('--max-lag', type=int, default=5, help='full CCF range (per-episode windows are short)')
    ap.add_argument('--nboot', type=int, default=5000, help='episode-bootstrap resamples')
    ap.add_argument('--seed', type=int, default=42)
    args = ap.parse_args()
    return run(args.trust_lag, args.max_lag, args.nboot, args.seed)


if __name__ == '__main__':
    raise SystemExit(main())
