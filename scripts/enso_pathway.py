#!/usr/bin/env python3
"""
Interannual ENSO pathway: does El Nino / La Nina explain March 2026's anomalously
warm deep-tropical source SST, and does ENSO predict ridge-inflow heating or
duration across the 48 episodes?

This is the one avenue flagged "untested" by the SST closing tests
(eulerian_source_sst.py / _deeptropical.py): March's deep-tropical origin SST is
98th-100th pct warm, plausibly ENSO-linked. Here we build a Nino 3.4 index from the
same ERA5 south-extension SST (which reaches 5 S, fully covering Nino 3.4:
5 S-5 N, 170 W-120 W = lat -5..5, lon 190..240) and test:

  1. Was March 2026 an El Nino? (Nino 3.4 anomaly + percentile)
  2. Does episode Nino 3.4 predict ridge heating (wcb_median / allseed) or
     duration across the 48 episodes? (the causal question)
  3. Is the warm deep-tropical SOURCE SST actually an ENSO signal?
     (Nino 3.4 vs the deep-tropical source-SST box)

Sanity-checked against known ENSO winters (1998, 2016 strong El Nino; 2000, 2008,
2011 La Nina).

Output: research_review/enso_pathway_n48.csv
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from scipy.stats import spearmanr, percentileofscore
import warnings; warnings.filterwarnings('ignore')

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / 'scripts'))
import ca_blocking_lib as lib
from eulerian_source_sst import load_targets_and_windows, partial_spearman

DD = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
OUT = REPO / 'research_review'
FIT_YEARS = list(range(1990, 2026)); CLIM_WINDOW = 5
NINO34 = dict(lat=(-5, 5), lon=(190, 240))   # 5S-5N, 170W-120W


def nino34_series():
    """Daily area-weighted Nino 3.4 SST from the ERA5 south-extension files."""
    ser = []
    for y in FIT_YEARS + [2026]:
        f = DD / f'sst_south_ext_{y}.nc'
        if not f.exists(): print('missing', f.name); continue
        ds = xr.open_dataset(f, engine='netcdf4')
        sub = ds['sst'].sel(latitude=slice(NINO34['lat'][1], NINO34['lat'][0]),
                            longitude=slice(NINO34['lon'][0], NINO34['lon'][1]))
        w = np.cos(np.deg2rad(sub.latitude))
        ser.append(pd.Series(sub.weighted(w).mean(('latitude', 'longitude')).values,
                             index=pd.to_datetime(ds.time.values)))
        ds.close()
    return pd.concat(ser).sort_index()


def window_anoms(full, cases, window_for):
    full = full[full.index.month.isin([1, 2, 3, 4])]
    fit = full[full.index.year.isin(FIT_YEARS)]
    _, diag = lib.standardize_with_trend(fit.index, fit.values, window=CLIM_WINDOW, verbose=False)
    out = {}
    for case in cases:
        s0, s1 = window_for(case)
        wd = pd.DatetimeIndex([d for d in pd.date_range(s0, s1, freq='D') if d in full.index])
        if len(wd) == 0: out[case] = (np.nan, np.nan); continue
        v = full.loc[wd].values
        cmean = lib.lookup_climatology(wd, diag['clim_mean_dict'])
        cstd = lib.lookup_climatology(wd, diag['clim_std_dict'])
        trend = diag['trend']['intercept'] + diag['trend']['slope'] * wd.year.values
        anom = np.nanmean(v - trend - cmean)
        out[case] = (anom, anom / np.nanmean(cstd))
    return out


def main():
    cases, targets, meta, window_for = load_targets_and_windows()
    full = nino34_series()
    anoms = window_anoms(full, cases, window_for)

    # per-year DJF-ish (Jan-Mar) mean anomaly for the sanity check
    rows = []
    for case in cases:
        if case not in targets.index: continue
        r = dict(case=case, nino34_degC=anoms[case][0], nino34_sanom=anoms[case][1])
        for m in targets.columns: r[m] = targets.loc[case, m]
        rows.append(r)
    df = pd.DataFrame(rows).set_index('case').join(meta[['peak_sanom', 'duration_days', 'month']])
    # attach deep-tropical source SST
    dtf = OUT / 'eulerian_source_sst_deeptropical_n48.csv'
    if dtf.exists():
        dt = pd.read_csv(dtf).set_index('case')[['dt_core_degC']]
        df = df.join(dt)
    hist = df.drop(index=[c for c in ['march_day5', 'latefeb_day5'] if c in df.index])

    print('=' * 78)
    print('ENSO (Nino 3.4, ERA5-derived) pathway, n_hist =', len(hist))
    print('=' * 78)

    # sanity check vs known ENSO winters
    print('Sanity check -- Nino 3.4 detrended anomaly (degC) for known ENSO episodes:')
    yr_anom = {str(c)[:4]: df.loc[c, 'nino34_degC'] for c in hist.index}
    for y in ['1998', '2016', '2010', '2000', '2008', '2011']:
        hits = {k: v for k, v in yr_anom.items() if k == y}
        if hits: print(f'  {y}: {list(hits.values())[0]:+.2f}  (expect + for 98/16/10 El Nino, - for 00/08/11 La Nina)')
    print()

    print('March 2026 Nino 3.4:')
    v = df.loc['march_day5', 'nino34_degC']; base = hist.nino34_degC.dropna()
    print(f'  anomaly {v:+.2f} degC ({percentileofscore(base, v):.0f}th pct of 48); '
          f'{"EL NINO-like" if v > 0.5 else "La Nina-like" if v < -0.5 else "ENSO-neutral"}')
    print(f'  Late Feb 2026: {df.loc["latefeb_day5","nino34_degC"]:+.2f} degC')
    print()

    print('Does ENSO predict ridge heating / duration across 48 episodes?')
    for tgt in ['wcb_median', 'wcb_mean', 'allseed_mean', 'duration_days', 'peak_sanom']:
        x = hist.nino34_degC.values; y = hist[tgt].values
        ok = np.isfinite(x) & np.isfinite(y); rho, p = spearmanr(x[ok], y[ok])
        print(f'  Nino34 vs {tgt:>13s}: rho = {rho:+.3f}  p = {p:.3f} (n={ok.sum()})' + (' *' if p < 0.05 else ''))
    print()

    print('Is the warm deep-tropical SOURCE SST an ENSO signal?')
    if 'dt_core_degC' in hist:
        x = hist.nino34_degC.values; y = hist.dt_core_degC.values
        ok = np.isfinite(x) & np.isfinite(y); rho, p = spearmanr(x[ok], y[ok])
        print(f'  Nino34 vs deep-tropical source SST (dt_core): rho = {rho:+.3f} p = {p:.3f} (n={ok.sum()})'
              + (' *' if p < 0.05 else ''))
        print(f'  March 2026: Nino34 {df.loc["march_day5","nino34_degC"]:+.2f}, dt_core SST '
              f'{df.loc["march_day5","dt_core_degC"]:+.2f} degC')
    print()

    # does ENSO add anything to heating beyond ascent-driven duration?
    hh = hist.dropna(subset=['allseed_mean', 'nino34_degC', 'duration_days'])
    r, p = partial_spearman(hh.allseed_mean.values, hh.nino34_degC.values, [hh.duration_days.values])
    print(f'Partial: allseed_mean ~ Nino34 | duration: r = {r:+.3f} p = {p:.3f} (n={len(hh)})')

    df.to_csv(OUT / 'enso_pathway_n48.csv')
    print(f'\nsaved -> {OUT / "enso_pathway_n48.csv"}')


if __name__ == '__main__':
    main()
