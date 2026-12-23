#!/usr/bin/env python3
"""
Deep-tropical source-SST vs ridge-inflow heating, across the 48 ridge episodes.

Closes the residual exposure flagged by three independent reviews: the companion
`eulerian_source_sst.py` test could only sample SUBTROPICAL SST (the upstream_pacific
files floor at 15 N), whereas the greatest-ascent parcels' low-level moisture legs
are largely DEEP-TROPICAL (66% of March's p>700 hPa steps are south of 15 N). The
reviewer asked specifically about SST at trajectory ORIGIN for those parcels.

This script uses the ERA5 southern-extension SST files (`sst_south_ext_<year>.nc`,
-5..16 N, fetched by get_sst_south_ext.py for all years 1990-2026) to test SST over
DEEP-TROPICAL source footprints (0-15 N) against 400-hPa inflow heating across the
48 episodes -- i.e. the reviewer's exact question, not the subtropical neighbour.

Same conventions as eulerian_source_sst.py (detrended standardize_with_trend; wcb
heating target already conditions on greatest-ascent parcels). Footprints are fixed
boxes only (the IVT fields live in upstream_pacific and stop at 15 N, so no
IVT-weighting is possible this far south -- fixed geography, as intended).

Output: research_review/eulerian_source_sst_deeptropical_n48.csv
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

# Deep-tropical source footprints (all within the south-ext coverage -5..16 N),
# where the greatest-ascent parcels' low-level moisture legs actually sit.
BOXES = {
    'dt_core':    dict(lat=(2, 14),  lon=(180, 240)),   # deep-tropical central/E Pacific
    'dt_central': dict(lat=(0, 14),  lon=(160, 215)),
    'dt_east':    dict(lat=(5, 14),  lon=(205, 245)),
}


def box_series():
    """Per-year daily box-mean SST series from the south-extension files."""
    series = {b: [] for b in BOXES}
    bsel = lambda da, box: da.sel(latitude=slice(box['lat'][1], box['lat'][0]),
                                  longitude=slice(box['lon'][0], box['lon'][1]))
    for y in FIT_YEARS + [2026]:
        f = DD / f'sst_south_ext_{y}.nc'
        if not f.exists():
            print(f'WARNING missing {f.name} -- skipping year {y}'); continue
        ds = xr.open_dataset(f, engine='netcdf4')
        sst = ds['sst']; t = pd.to_datetime(ds.time.values)
        # south-ext latitude may be descending; .sel slice handles both via (hi,lo)
        for b, box in BOXES.items():
            sub = bsel(sst, box)
            if sub.latitude.size == 0:  # try ascending order
                sub = sst.sel(latitude=slice(box['lat'][0], box['lat'][1]),
                              longitude=slice(box['lon'][0], box['lon'][1]))
            w = np.cos(np.deg2rad(sub.latitude))
            series[b].append(pd.Series(sub.weighted(w).mean(('latitude', 'longitude')).values, index=t))
        ds.close()
    return series


def window_means(series_list, cases, window_for):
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
        anom = v - trend - cmean
        raw = v - lib.lookup_climatology(wd, cm0)
        out[case] = (np.nanmean(anom), np.nanmean(anom / cstd), np.nanmean(raw))
    return out


def main():
    cases, targets, meta, window_for = load_targets_and_windows()
    series = box_series()
    res = {b: window_means(series[b], cases, window_for) for b in BOXES}

    rows = []
    for case in cases:
        if case not in targets.index: continue
        r = dict(case=case)
        for m in targets.columns: r[m] = targets.loc[case, m]
        for b in BOXES:
            r[f'{b}_degC'], r[f'{b}_sanom'], r[f'{b}_raw'] = res[b][case]
        rows.append(r)
    df = pd.DataFrame(rows).set_index('case').join(meta[['peak_sanom', 'duration_days', 'month']])
    hist = df.drop(index=[c for c in ['march_day5', 'latefeb_day5'] if c in df.index])

    print('=' * 80)
    print('DEEP-TROPICAL (0-15N) source-SST vs 400hPa inflow heating   n_hist =', len(hist))
    print('(the reviewer\'s exact question; compare to the subtropical eulerian_source_sst.py)')
    print('=' * 80)
    print(f'{"heating":>13s} {"footprint":>11s} {"unit":>6s}   rho      p')
    for tm in ['wcb_median', 'wcb_mean', 'allseed_mean']:
        for b in BOXES:
            for u in ['degC', 'sanom', 'raw']:
                x = hist[f'{b}_{u}'].values; yv = hist[tm].values
                ok = np.isfinite(x) & np.isfinite(yv); rho, p = spearmanr(x[ok], yv[ok])
                print(f'{tm:>13s} {b:>11s} {u:>6s}  {rho:+.3f}  {p:.3f} (n={ok.sum()})' + (' *' if p < 0.05 else ''))
        print()

    # partial-correlation stress test on allseed_mean vs dt_core (parallels subtropical)
    print('-' * 80); print('Partial-correlation: allseed_mean ~ dt_core_degC')
    hh = hist.dropna(subset=['allseed_mean', 'dt_core_degC', 'peak_sanom', 'duration_days', 'month'])
    y, x = hh.allseed_mean.values, hh.dt_core_degC.values
    print(f'  raw  rho={spearmanr(x, y)[0]:+.3f} p={spearmanr(x, y)[1]:.3f} (n={len(hh)})')
    for nm, cs in [('ctrl peak+dur+month', [hh.peak_sanom.values, hh.duration_days.values, hh.month.values])]:
        r, p = partial_spearman(y, x, cs); print(f'  {nm}: r={r:+.3f} p={p:.3f}')

    print('-' * 80); print('Case placement (dt_core detrended degC):')
    base = hist.dt_core_degC.dropna()
    for case, lab in [('march_day5', 'March 2026'), ('latefeb_day5', 'Late Feb 2026')]:
        if case in df.index and np.isfinite(df.loc[case, 'dt_core_degC']):
            v = df.loc[case, 'dt_core_degC']
            print(f'  {lab:>14s}: deep-trop SST {v:+.2f}degC ({percentileofscore(base, v):.0f}pct)')

    df.to_csv(OUT / 'eulerian_source_sst_deeptropical_n48.csv')
    print(f'\nsaved -> {OUT / "eulerian_source_sst_deeptropical_n48.csv"}')


if __name__ == '__main__':
    main()
