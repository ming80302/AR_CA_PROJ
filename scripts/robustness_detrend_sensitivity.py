#!/usr/bin/env python
"""
Robustness check (A): is the "2026 set a new 1990-2025 record" verdict for the
three standardized-anomaly metrics (Sierra T2M, CA T700, CA Z500) sensitive to
the detrending model used to build the climatology?

The brief (research_review/march2026_anomaly_brief.html) scores 2026 out-of-sample
against a FROZEN 1990-2025 baseline that includes a Theil-Sen linear year-trend
(ca_blocking_lib.standardize_with_trend). rev_1 point 2 asked whether rank-1 and
the reported sigma survive alternative trend models, since the record margins are
small (0.38 / 0.70 / 0.43 sigma) and depend on the extrapolated trend to 2026.

This script recomputes, for each metric, under three trend models:
    - theilsen : the current/default robust linear fit (reference)
    - none     : no year-trend at all (flat climatology)
    - quadratic: 2nd-order polynomial in year, fit on annual-mean residuals
the 1990-2025 historical peak sigma, the 2026 peak sigma (scored against the frozen
baseline + trend extrapolated to 2026), the record margin, and whether 2026 still
ranks #1. It reuses ca_blocking_lib's climatology/lookup primitives verbatim so the
'theilsen' column reproduces the brief's numbers (3.01/2.63, 3.09/2.39, 2.72/2.29)
as a self-check; only the trend step is swapped.

Read-only: opens the existing per-year caches in DATA_DIR, writes one CSV + a table
to stdout. No ERA5 refetch, no notebook state.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import ca_blocking_lib as lib  # noqa: E402

DATA_DIR = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
FIT_YEARS = range(1990, 2026)      # frozen fit; 2026 held out
OOS_YEAR = 2026
WINDOW = 5
MONTHS = (1, 2, 3, 4)
OUT_CSV = SCRIPT_DIR.parent / 'research_review' / 'detrend_sensitivity_records.csv'


# ---------------------------------------------------------------------------
# Trend models. Each returns (trend_lookup_over_fit_rows, extrapolate_fn(year)).
# trend_lookup is the per-row baseline shift on the FIT years; extrapolate_fn
# gives the same model's value at an out-of-sample year.
# ---------------------------------------------------------------------------
def _trend_fit(residual0, years, model, label):
    """residual0 = vals - flat_clim_mean (aligned to `years`)."""
    if model == 'theilsen':
        trend_lookup, info = lib.fit_year_trend(residual0, years, label=label,
                                                method='theilsen', verbose=False)
        slope, intercept = info['slope'], info['intercept']
        return trend_lookup, (lambda yr: intercept + slope * yr)
    if model == 'none':
        return np.zeros_like(residual0, dtype=float), (lambda yr: 0.0)
    if model == 'quadratic':
        # fit on ANNUAL-MEAN residuals, same aggregation as fit_year_trend
        annual = pd.Series(residual0, index=years).groupby(level=0).mean()
        x = annual.index.values.astype(float)
        coefs = np.polyfit(x, annual.values, 2)
        trend_lookup = np.polyval(coefs, np.asarray(years, dtype=float))
        return trend_lookup, (lambda yr: float(np.polyval(coefs, yr)))
    raise ValueError(f'unknown model {model!r}')


def standardize(time_index, vals, model, label):
    """standardize_with_trend logic (lib lines 296-309) with a pluggable trend model.
    Returns (sanom, clim_mean_dict, clim_std_dict, extrapolate_fn).
    """
    time_index = pd.DatetimeIndex(time_index)
    years = time_index.year.values
    clim_mean0 = lib.climatology_dict(time_index, vals, window=WINDOW, compute_std=False)
    m0 = lib.lookup_climatology(time_index, clim_mean0)
    residual0 = vals - m0
    trend_lookup, extrap = _trend_fit(residual0, years, model, label)
    detrended = vals - trend_lookup
    clim_mean, clim_std = lib.climatology_dict(time_index, detrended, window=WINDOW, compute_std=True)
    m = lib.lookup_climatology(time_index, clim_mean)
    s = lib.lookup_climatology(time_index, clim_std)
    sanom = (detrended - m) / s
    return sanom, clim_mean, clim_std, extrap


def score_oos(time_index, vals, clim_mean_dict, clim_std_dict, extrap, year):
    """Out-of-sample sigma: (vals - trend(year) - frozen_mean) / frozen_std."""
    m = lib.lookup_climatology(time_index, clim_mean_dict)
    s = lib.lookup_climatology(time_index, clim_std_dict)
    return (vals - extrap(year) - m) / s


# ---------------------------------------------------------------------------
# Data loaders -- mirror CA_t2m_2026_record_placement.ipynb cells 4/6/8
# ---------------------------------------------------------------------------
def load_t2m(years):
    files = [DATA_DIR / f't2m_sierra_{y}.nc' for y in years]
    ds = xr.open_mfdataset([f for f in files if f.exists()])
    s = ds['t2m'].to_series()
    s = s[s.index.month.isin(MONTHS)].sort_index()
    return pd.DataFrame({'t2m': s.values}, index=pd.DatetimeIndex(s.index))


def load_zt(years):
    files = [DATA_DIR / f'z500_t700_ca_{y}.nc' for y in years]
    ds = lib.open_yearly_dataset([f for f in files if f.exists()])
    return lib.box_average_df(ds, ['z500', 't700'], months=MONTHS)


def build_series():
    """Return dict var -> (fit_df_index, fit_vals, oos_index, oos_vals)."""
    out = {}
    t2m_fit = load_t2m(FIT_YEARS)
    t2m_oos = load_t2m([OOS_YEAR])
    out['t2m (Sierra)'] = (t2m_fit.index, t2m_fit['t2m'].values,
                           t2m_oos.index, t2m_oos['t2m'].values)
    zt_fit = load_zt(FIT_YEARS)
    zt_oos = load_zt([OOS_YEAR])
    for col, name in [('t700', 't700 (CA)'), ('z500', 'z500 (CA)')]:
        out[name] = (zt_fit.index, zt_fit[col].values, zt_oos.index, zt_oos[col].values)
    return out


MODELS = ['theilsen', 'none', 'quadratic']


def main():
    series = build_series()
    rows = []
    for var, (fit_idx, fit_vals, oos_idx, oos_vals) in series.items():
        for model in MODELS:
            sanom_fit, cm, cs, extrap = standardize(fit_idx, fit_vals, model, f'{var}/{model}')
            hist_peak = np.nanmax(sanom_fit)
            sanom_oos = score_oos(oos_idx, oos_vals, cm, cs, extrap, OOS_YEAR)
            peak_2026 = np.nanmax(sanom_oos)
            margin = peak_2026 - hist_peak
            # percentile of 2026 peak among all historical daily sanom
            pct = 100.0 * np.mean(sanom_fit[~np.isnan(sanom_fit)] < peak_2026)
            rows.append(dict(variable=var, trend_model=model,
                             hist_record_sigma=round(float(hist_peak), 3),
                             peak_2026_sigma=round(float(peak_2026), 3),
                             margin_sigma=round(float(margin), 3),
                             rank1=bool(peak_2026 > hist_peak),
                             pct_of_hist_daily=round(float(pct), 2)))
    df = pd.DataFrame(rows)
    df.to_csv(OUT_CSV, index=False)

    # pretty print grouped by variable
    pd.set_option('display.width', 120)
    print('\nDetrend-sensitivity of the three standardized-anomaly records')
    print(f'Fit: {FIT_YEARS.start}-{FIT_YEARS.stop - 1} (frozen, 2026 held out); '
          f'window=+/-{WINDOW}d; months={MONTHS}\n')
    for var in series:
        sub = df[df.variable == var].set_index('trend_model')
        print(f'--- {var} ---')
        print(sub[['hist_record_sigma', 'peak_2026_sigma', 'margin_sigma',
                   'rank1', 'pct_of_hist_daily']].to_string())
        print()
    allrank = df['rank1'].all()
    print(f'2026 ranks #1 under ALL trend models for ALL three metrics: {allrank}')
    print(f'CSV -> {OUT_CSV}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
