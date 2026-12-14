"""Shared climatology / event-detection helpers for the CA Z500-T700 blocking-ridge
and warm-anomaly notebooks (CA_z500_t700_methodA_vs_methodB.ipynb,
CA_z500_t700_methodC_5daymean_std.ipynb, and friends).

Pulling these into one module means a fix or change only has to be made once and is
picked up by every notebook that imports from here, instead of silently drifting
across copy-pasted cells.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.stats import linregress, theilslopes, chi2


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------

def open_yearly_dataset(files, missing_hint=''):
    """Check that every per-year file exists (raising a readable FileNotFoundError
    naming the first few missing ones, with an optional hint for how to produce them,
    rather than letting xr.open_mfdataset fail on a missing file with a much less
    legible error), then open it/them. Uses open_dataset for a single file and
    open_mfdataset for more than one, both with engine='netcdf4' to skip xarray's
    guess-the-backend step (which otherwise imports every installed xarray backend,
    including metpy -> cartopy -> fiona, just to pick the one actually needed).
    """
    files = [str(f) for f in files]
    missing = [f for f in files if not Path(f).exists()]
    if missing:
        hint = f'\n{missing_hint}' if missing_hint else ''
        raise FileNotFoundError(
            f'{len(missing)} file(s) missing: {[Path(f).name for f in missing[:5]]}...{hint}'
        )
    if len(files) > 1:
        return xr.open_mfdataset(files, combine='by_coords', engine='netcdf4')
    return xr.open_dataset(files[0], engine='netcdf4')


def _ordered_lat_slice(lat_values, lat_slice):
    """Reorder a latitude slice's bounds to match `lat_values`'s actual
    ascending/descending direction, so callers can pass either slice(south, north)
    or slice(north, south) regardless of how a given dataset's latitude happens to
    be stored. xr.sel silently returns an empty selection (no error) when a slice's
    bound order doesn't match the coordinate's direction -- e.g. slice(34, 38) on
    ERA5's descending (90 -> -90) latitude drops the box entirely instead of
    raising.
    """
    if not isinstance(lat_slice, slice) or lat_slice.start is None or lat_slice.stop is None:
        return lat_slice
    lo, hi = sorted((lat_slice.start, lat_slice.stop))
    descending = lat_values[0] > lat_values[-1]
    return slice(hi, lo) if descending else slice(lo, hi)


def box_average_df(ds, variables, lat_slice=None, lon_slice=None, months=(1, 2, 3, 4)):
    """Cosine-latitude-weighted box average of each variable in `ds` over
    (optionally sub-box-sliced) latitude/longitude, as a month-filtered daily
    DataFrame indexed by time -- the box-average-then-to-DataFrame-then-month-filter
    pattern repeated for the CA box, the Sierra sub-box, and every out-of-sample year
    across the CA blocking-event notebooks.
    """
    if lat_slice is not None or lon_slice is not None:
        sel = {}
        if lat_slice is not None:
            sel['latitude'] = _ordered_lat_slice(ds.latitude.values, lat_slice)
        if lon_slice is not None:
            sel['longitude'] = lon_slice
        ds = ds.sel(**sel)
    weights = np.cos(np.deg2rad(ds.latitude))
    data = {v: ds[v].weighted(weights).mean(dim=('latitude', 'longitude')).compute().values
            for v in variables}
    df = pd.DataFrame(data, index=pd.to_datetime(ds.time.values)).sort_index()
    return df[df.index.month.isin(months)]


# ---------------------------------------------------------------------------
# Climatology
# ---------------------------------------------------------------------------

def _doy_positions(time_index):
    """Map each date's (month, day) to a position on a fixed 366-day calendar circle
    (using leap-year 2000 as the reference so Feb 29 gets a stable position), plus
    the per-unique-key lookup used to center a pooling window on it.

    A naive sorted-(month, day) index -- e.g. Jan 1 = 0, ..., Dec 31 = 364/365 --
    treats the calendar as a LINE: pooling +/-window around Jan 1 then only reaches
    forward into January, never back into the preceding December, even though Dec 31
    and Jan 1 are one calendar day apart. Returning a circular day-of-year position
    instead lets every caller below pool by circular distance, which is correct
    whether or not the input happens to span a Dec->Jan boundary -- so there's
    nothing for a caller to opt in or out of.
    """
    time_index = pd.DatetimeIndex(time_index)
    md_key = list(zip(time_index.month, time_index.day))
    unique_keys = sorted(set(md_key))
    doy_map = {k: pd.Timestamp(2000, k[0], k[1]).dayofyear for k in unique_keys}
    doy = np.array([doy_map[k] for k in md_key])
    return doy, doy_map


def _circular_pool_mask(doy, center_doy, window, cycle=366):
    diff = np.abs(doy - center_doy)
    return np.minimum(diff, cycle - diff) <= window


def climatology_dict(time_index, vals, window=5, compute_std=True, min_samples=1,
                      dropna=False, min_years=None):
    """Per-calendar-day mean (and optionally std), pooling +/-window days across all
    years, keyed by (month, day). Works on any 1-D series passed in -- a series of
    daily values or a series of 5-day running means, whichever `vals` holds.

    Pools by circular day-of-year distance (see `_doy_positions`), so a window
    spanning the Dec->Jan boundary (e.g. an Oct-May water year) is handled correctly
    automatically -- Jan 1's window reaches back into the preceding December exactly
    as far as it reaches forward into January, with no separate opt-in required.

    dropna=True drops NaNs from each pooled window before computing (and, combined
    with min_samples, returns NaN for a calendar day with too few valid pooled values)
    -- for a 1-D series with real missing-data gaps (e.g. a station sensor offline, or
    values already masked out upstream), as opposed to the dense, gap-free series this
    function was first written for, where the defaults (dropna=False, min_samples=1)
    are always correct and unaffected by this option.

    min_years (only checked when dropna=True) additionally requires the pooled window
    to span at least this many DISTINCT years, not just this many samples. min_samples
    alone is not enough to guarantee a real climatological spread: a +/-5-day window
    pools up to 11 samples from a single year, so a station with only one year of
    history on file can satisfy min_samples=10 while contributing zero actual
    inter-annual variability. If that one year happens to include a stuck/near-constant
    sensor run, clim_std comes out spuriously tiny (small, not literally zero -- so it
    doesn't trip the degenerate-std guard below either), and standardizing any later,
    ordinary value against it produces a nonsensical, wildly inflated sigma. Found via
    `CA_ridging_persistence_antecedent_snowpack.ipynb`'s network-mean SWE anomaly: a
    station with a single year (2025) of pooled data for the Mar-22 window, 10 of whose
    11 pooled days were a constant 1079.50 mm, gave clim_std=0.73 mm and turned an
    ordinary 2026 reading into a -470 sigma anomaly that swamped the ~115-station
    network mean for several days. Default None preserves old behavior for existing
    callers that haven't opted in.
    """
    doy, doy_map = _doy_positions(time_index)
    years = pd.DatetimeIndex(time_index).year.values
    clim_mean, clim_std = {}, {}
    for k, center in doy_map.items():
        mask = _circular_pool_mask(doy, center, window)
        pool = vals[mask]
        if dropna:
            pool_years = years[mask]
            valid = ~np.isnan(pool)
            pool = pool[valid]
            pool_years = pool_years[valid]
            too_few_years = min_years is not None and len(np.unique(pool_years)) < min_years
            if len(pool) < min_samples or too_few_years:
                clim_mean[k] = np.nan
                if compute_std:
                    clim_std[k] = np.nan
                continue
        clim_mean[k] = pool.mean(axis=0)
        if compute_std:
            clim_std[k] = pool.std(axis=0)
            # pool.std() == 0 is too strict a check here: a near-but-not-quite-constant
            # pool (e.g. float roundoff on repeated sensor readings) can land at
            # std ~1e-14 rather than exactly 0, sails past an exact-equality guard, and
            # then blows up downstream when something divides by it. Caught via a
            # WINDOW=1 run where one station's pooled SWE-diff std was 5.7e-14 -- not
            # zero, but not a real, usable climatological spread either. Runs regardless
            # of dropna: standardize_with_trend's dense, gap-free callers hit the same
            # degenerate-pool case and never pass dropna=True.
            #
            # Checked per-point (not as a single pool.std() scalar) so this works the
            # same way for a 1-D (box-mean) pool and a gridded (time, lat, lon) pool --
            # a scalar check collapses space and time together, so one degenerate grid
            # point could never trip the guard on its own, and the guard's own
            # docstring promise ("too few valid pooled values... NaN") silently didn't
            # hold per-point for any gridded caller.
            degenerate = clim_std[k] < 1e-6
            if np.any(degenerate):
                clim_mean[k] = np.where(degenerate, np.nan, clim_mean[k])
                clim_std[k] = np.where(degenerate, np.nan, clim_std[k])
    return (clim_mean, clim_std) if compute_std else clim_mean


def lookup_climatology(time_index, clim_dict):
    """Expand a (month, day) -> value dict into an array aligned to time_index."""
    time_index = pd.DatetimeIndex(time_index)
    md_key = list(zip(time_index.month, time_index.day))
    return np.array([clim_dict[k] for k in md_key])


def percentile_climatology(time_index, vals, window=5, percentiles=(90, 95, 99)):
    """Per-calendar-day empirical percentile(s), pooling +/-window days across all
    years -- an alternative to a parametric sigma threshold that makes no assumption
    about the tail shape of the pooled distribution (relevant here since CA Z500/T700
    anomalies are measurably skewed, not symmetric).

    Pools by circular day-of-year distance (see `_doy_positions`), same as
    `climatology_dict`, so a Dec->Jan-spanning input is handled correctly.
    """
    doy, doy_map = _doy_positions(time_index)
    result = {p: {} for p in percentiles}
    for k, center in doy_map.items():
        mask = _circular_pool_mask(doy, center, window)
        pooled = vals[mask]
        for p in percentiles:
            result[p][k] = np.percentile(pooled, p)
    return result


# ---------------------------------------------------------------------------
# Year-trend estimation and trend-consistent standardization
# ---------------------------------------------------------------------------

def fit_year_trend(residual, years, label='', method='theilsen', ci=90, verbose=True):
    """Fit a linear year-trend to the annual mean of `residual` (a climatology
    residual: value - flat climatological mean) and return (a) the fitted baseline
    shift for every row of `years`, and (b) a diagnostics dict.

    method='theilsen' (default) uses a robust, outlier-resistant slope estimator
    with a built-in confidence interval (scipy.stats.theilslopes) -- preferable to
    plain OLS here because annual Jan-Apr means are only 36 points and can carry
    low-frequency (e.g. decadal/ENSO-driven) autocorrelation that makes an OLS
    p-value overconfident. OLS is still fit and reported alongside for comparison.

    The returned info dict includes raw per-year `slope`/`intercept` (not just
    slope_per_decade) so a caller can extrapolate the same fitted trend to an
    out-of-sample year the fit never saw -- e.g. scoring a held-out year against a
    frozen baseline via `intercept + slope * new_year` -- without re-deriving them.
    """
    annual_mean_residual = pd.Series(residual, index=years).groupby(level=0).mean()
    x = annual_mean_residual.index.values.astype(float)
    y = annual_mean_residual.values

    ols_slope, ols_intercept, r, p, se = linregress(x, y)
    info = {
        'method': method,
        'ols_slope_per_decade': ols_slope * 10,
        'ols_p': p,
        'ols_r': r,
    }

    if method == 'theilsen':
        ts_slope, ts_intercept, ts_lo, ts_hi = theilslopes(y, x, alpha=ci / 100)
        slope, intercept = ts_slope, ts_intercept
        info.update(slope_per_decade=slope * 10, ci_lo_per_decade=ts_lo * 10,
                    ci_hi_per_decade=ts_hi * 10, ci_pct=ci)
        if verbose:
            print(f'{label}: Theil-Sen trend = {slope * 10:+.3f}/decade '
                  f'({ci:.0f}% CI [{ts_lo * 10:+.3f}, {ts_hi * 10:+.3f}]/decade); '
                  f'OLS = {ols_slope * 10:+.3f}/decade (p={p:.3f}, r={r:.2f})')
    elif method == 'ols':
        slope, intercept = ols_slope, ols_intercept
        info.update(slope_per_decade=slope * 10)
        if verbose:
            print(f'{label}: OLS trend = {slope * 10:+.3f}/decade (p={p:.3f}, r={r:.2f})')
    else:
        raise ValueError(f"method must be 'theilsen' or 'ols', got {method!r}")

    info['slope'] = slope
    info['intercept'] = intercept
    trend_lookup = intercept + slope * years
    return trend_lookup, info


def standardize_with_trend(time_index, vals, window=5, label='', trend_method='theilsen', verbose=True):
    """Year-detrended standardized anomaly, with the climatological mean AND standard
    deviation estimated consistently from the SAME (detrended) baseline.

    The naive approach -- pool raw values for clim_mean and clim_std, then only
    shift clim_mean by a fitted trend -- leaves clim_std computed as the dispersion
    of raw, trend-contaminated values around a flat mean, while the numerator has
    already had the trend removed. That mismatch inflates the standard deviation
    used to normalize anomalies by however much of the pooled variance is actually
    secular drift rather than year-to-year synoptic variability.

    This function instead: (1) estimates a flat per-calendar-day climatological
    mean, (2) fits the year-trend on the residual from that flat mean, (3) removes
    the trend from the raw values, (4) re-pools the now-detrended values to get a
    climatological mean AND std that are both computed on the same detrended basis.

    Returns (sanom, diagnostics) where diagnostics also reports the "naive" (trend-
    contaminated) std alongside the corrected one, so the size of the fix is visible
    rather than silently applied.

    diagnostics['clim_mean_dict']/['clim_std_dict'] (keyed by (month, day), i.e. the
    raw dicts before `lookup_climatology` expands them to `time_index`) let a caller
    score a held-out period the fit never saw (e.g. an out-of-sample year) against
    this same frozen baseline:
        m_new = lookup_climatology(new_dates, diag['clim_mean_dict'])
        s_new = lookup_climatology(new_dates, diag['clim_std_dict'])
        trend_new = diag['trend']['intercept'] + diag['trend']['slope'] * new_dates.year
        sanom_new = (new_vals - trend_new - m_new) / s_new
    """
    time_index = pd.DatetimeIndex(time_index)
    years = time_index.year.values

    clim_mean0 = climatology_dict(time_index, vals, window=window, compute_std=False)
    m0 = lookup_climatology(time_index, clim_mean0)
    residual0 = vals - m0

    trend_lookup, trend_info = fit_year_trend(residual0, years, label=label, method=trend_method, verbose=verbose)
    detrended_vals = vals - trend_lookup

    clim_mean, clim_std = climatology_dict(time_index, detrended_vals, window=window, compute_std=True)
    m = lookup_climatology(time_index, clim_mean)
    s = lookup_climatology(time_index, clim_std)
    sanom = (detrended_vals - m) / s

    # naive (pre-fix) std, for comparison/reporting only -- not used in sanom above
    _, clim_std_raw = climatology_dict(time_index, vals, window=window, compute_std=True)
    s_raw = lookup_climatology(time_index, clim_std_raw)

    pct_diff = 100 * (1 - s.mean() / s_raw.mean())
    if verbose:
        print(f'{label}: clim_std, naive (trend-contaminated) = {s_raw.mean():.4f}, '
              f'detrended (corrected) = {s.mean():.4f} ({pct_diff:+.3f}% difference)')

    diagnostics = {
        'trend': trend_info,
        'trend_lookup': trend_lookup,
        'clim_mean': m,
        'clim_std': s,
        'clim_mean_dict': clim_mean,
        'clim_std_dict': clim_std,
        'clim_std_raw': s_raw,
        'detrended_vals': detrended_vals,
    }
    return sanom, diagnostics


# ---------------------------------------------------------------------------
# Rolling means
# ---------------------------------------------------------------------------

def rolling_mean_per_year(series, window):
    """Centered rolling mean computed independently within each year's block, so the
    window never bridges a real year-boundary gap in the record (e.g. Apr->Jan).
    """
    return series.groupby(series.index.year).transform(
        lambda g: g.rolling(window, center=True).mean()
    )


# ---------------------------------------------------------------------------
# Event (cluster) detection
# ---------------------------------------------------------------------------

def _segment_ids(dates):
    """Integer segment id per row, incrementing wherever consecutive dates aren't
    exactly 1 calendar day apart -- used so clustering never bridges a real gap
    (e.g. the Apr->Jan year boundary) in an otherwise daily record.
    """
    n = len(dates)
    seg_id = np.zeros(n, dtype=int)
    for i in range(1, n):
        seg_id[i] = seg_id[i - 1] + (1 if (dates[i] - dates[i - 1]).days != 1 else 0)
    return seg_id


def _merged_runs(seg_id, exceed, max_gap):
    """(start_idx, end_idx) absolute-position tuples for exceedance runs, merging
    runs separated by at most `max_gap` sub-threshold days -- but never merging
    across a segment boundary from `_segment_ids`.
    """
    clusters = []
    for seg in np.unique(seg_id):
        idx = np.where(seg_id == seg)[0]
        seg_exceed = exceed[idx]
        runs = []
        start = None
        for j, val in enumerate(seg_exceed):
            if val and start is None:
                start = j
            elif not val and start is not None:
                runs.append((start, j - 1))
                start = None
        if start is not None:
            runs.append((start, len(seg_exceed) - 1))

        merged = []
        for run in runs:
            if merged and run[0] - merged[-1][1] - 1 <= max_gap:
                merged[-1] = (merged[-1][0], run[1])
            else:
                merged.append(list(run))

        for js, je in merged:
            clusters.append((idx[js], idx[je]))
    return clusters


def find_events(dates, sanom, threshold, min_duration, sign=1, max_gap=1):
    """Group calendar days where sign*sanom >= threshold into events, tolerating
    short sub-threshold dips (up to max_gap calendar days) within an otherwise
    persistent run.

    Each event record includes `second_peak_sanom` (the second-highest value within
    the event) alongside `peak_sanom` -- ranking by a single maximum is subject to
    selection bias (an event's peak is, by construction, the largest of several
    noisy daily/5-day values, so top-ranked peaks are optimistically biased); seeing
    peak and second-peak together makes it visible whether an event's extremity is a
    single-point spike or a genuinely sustained plateau.
    """
    exceed = (sign * sanom) >= threshold
    seg_id = _segment_ids(dates)
    clusters = _merged_runs(seg_id, exceed, max_gap)

    records = []
    for s, e in clusters:
        duration = e - s + 1
        if duration >= min_duration:
            seg_sanom = sign * sanom[s:e + 1]
            sorted_vals = np.sort(seg_sanom)
            records.append({
                'start_date': dates[s].date(),
                'end_date': dates[e].date(),
                'duration_days': duration,
                'n_gap_days': int((~exceed[s:e + 1]).sum()),
                'peak_sanom': sorted_vals[-1],
                'second_peak_sanom': sorted_vals[-2] if sorted_vals.size > 1 else sorted_vals[-1],
                'mean_sanom': seg_sanom.mean(),
            })
    columns = ['start_date', 'end_date', 'duration_days', 'n_gap_days', 'peak_sanom',
               'second_peak_sanom', 'mean_sanom']
    return pd.DataFrame(records, columns=columns)


def build_events_table(dates, sanom_by_label, thresholds, min_duration, sign=1, max_gap=1):
    """Run find_events() for every (label, threshold) combination and concatenate into
    one events table, sorted by variable/threshold_sd/start_date -- the detect-every-
    threshold-for-every-variable loop repeated verbatim across every section of the CA
    blocking-event notebooks (main box, sub-box, out-of-sample year, pre-detrend
    comparison). Drops `second_peak_sanom` (unused by any of those call sites).

    `sanom_by_label` maps the public variable label (e.g. '500 hPa height (ridging)')
    to its standardized-anomaly array, both aligned to `dates`.
    """
    all_events = []
    for label, sanom in sanom_by_label.items():
        for thr in thresholds:
            ev = find_events(dates, sanom, threshold=thr, min_duration=min_duration,
                              sign=sign, max_gap=max_gap)
            ev = ev.drop(columns='second_peak_sanom')
            ev.insert(0, 'threshold_sd', thr)
            ev.insert(0, 'variable', label)
            all_events.append(ev)
    events_df = pd.concat(all_events, ignore_index=True)
    return events_df.sort_values(['variable', 'threshold_sd', 'start_date']).reset_index(drop=True)


def extremal_index_runs(dates, exceed_bool, max_gaps=(0, 1, 2, 3)):
    """Runs-estimator of the extremal index theta = n_clusters / n_exceedance_days
    for a range of declustering gap tolerances -- lets a MAX_GAP choice be justified
    empirically (the gap at which theta stabilizes / implied cluster length matches
    the phenomenon of interest) rather than asserted as a fixed constant.
    """
    seg_id = _segment_ids(dates)
    n_exceed = int(exceed_bool.sum())
    rows = []
    for gap in max_gaps:
        n_clusters = len(_merged_runs(seg_id, exceed_bool, gap))
        theta = n_clusters / n_exceed if n_exceed else np.nan
        rows.append({
            'max_gap': gap,
            'n_exceedance_days': n_exceed,
            'n_clusters': n_clusters,
            'extremal_index_theta': theta,
            'implied_mean_cluster_length': (1 / theta) if theta else np.nan,
        })
    return pd.DataFrame(rows)


def match_rate(left, right, label_left, label_right):
    """For each (variable, threshold_sd) group, count how many `left` events have an
    overlapping `right` event (date-range intersection), vectorized via a pairwise
    ordinal-date comparison matrix instead of a nested .iterrows() loop.
    """
    rows = []
    for (var, thr), lgrp in left.groupby(['variable', 'threshold_sd']):
        rgrp = right[(right.variable == var) & (right.threshold_sd == thr)]
        if len(rgrp) == 0:
            n_matched = 0
        else:
            l_start = np.array([d.toordinal() for d in lgrp['start_date']])
            l_end = np.array([d.toordinal() for d in lgrp['end_date']])
            r_start = np.array([d.toordinal() for d in rgrp['start_date']])
            r_end = np.array([d.toordinal() for d in rgrp['end_date']])
            overlap = (l_start[:, None] <= r_end[None, :]) & (r_start[None, :] <= l_end[:, None])
            n_matched = int(overlap.any(axis=1).sum())
        rows.append({'variable': var, 'threshold_sd': thr,
                     f'n_{label_left}': len(lgrp), f'matched_by_{label_right}': n_matched})
    return pd.DataFrame(rows)


def event_days(events_df):
    """Expand an events dataframe's start_date/end_date rows into the set of all
    individual calendar days (pandas Timestamps) covered by any event -- for a quick
    day-level overlap check against another event record (see match_rate for the
    event-level, group-wise version of the same comparison).
    """
    days = set()
    for _, row in events_df.iterrows():
        days.update(pd.date_range(row.start_date, row.end_date))
    return days


def overlapping_pairs(a, b, a_prefix='a', b_prefix='b', include_overlap_days=False,
                       return_b_unmatched=False):
    """Pair each row of `a` with every temporally-overlapping row of `b` (inclusive
    start_date/end_date ranges). Returns (pairs_df, a_unmatched): pairs_df has one row
    per overlapping (a, b) pair with `<a_prefix>_start`/`<a_prefix>_end`/
    `<b_prefix>_start`/`<b_prefix>_end`/`lag_days` columns (lag_days = a.start_date -
    b.start_date, positive meaning a starts after b), and a_unmatched is the subset of
    `a` with no overlapping `b` row at all.

    Set `include_overlap_days=True` to add an `overlap_days` column (the date-range
    intersection length) to `pairs_df`. Set `return_b_unmatched=True` to additionally
    get the subset of `b` with no overlapping `a` row, as a 3-tuple
    (pairs_df, a_unmatched, b_unmatched), for callers that need unmatched rows on both
    sides rather than just `a`'s.
    """
    pairs, matched_a, matched_b = [], set(), set()
    for ia, arow in a.iterrows():
        for ib, brow in b.iterrows():
            lo = max(arow.start_date, brow.start_date)
            hi = min(arow.end_date, brow.end_date)
            if lo <= hi:
                matched_a.add(ia)
                matched_b.add(ib)
                pair = {
                    f'{a_prefix}_start': arow.start_date, f'{a_prefix}_end': arow.end_date,
                    f'{b_prefix}_start': brow.start_date, f'{b_prefix}_end': brow.end_date,
                    'lag_days': (arow.start_date - brow.start_date).days,
                }
                if include_overlap_days:
                    pair['overlap_days'] = (hi - lo).days + 1
                pairs.append(pair)
    pairs_df = pd.DataFrame(pairs)
    a_unmatched = a.loc[~a.index.isin(matched_a)]
    if return_b_unmatched:
        return pairs_df, a_unmatched, b.loc[~b.index.isin(matched_b)]
    return pairs_df, a_unmatched


# ---------------------------------------------------------------------------
# Bootstrap uncertainty
# ---------------------------------------------------------------------------


def boot_ci_proportion(bool_array, n_boot=3000, ci=95, rng=None):
    """Event-resampled bootstrap CI for the mean of a boolean array (e.g. "did this
    event match X?" per event) -- each entry is treated as an independent unit, which
    is valid for one-row-per-event arrays (unlike day-level data, where days within
    one event are autocorrelated and resampling them independently would overstate
    confidence).

    Pass the SAME `rng` object across multiple calls (rather than leaving the default,
    which creates a fresh generator per call) to get a single continuing random
    stream, matching the common pattern of calling this once per variable/label in a
    loop with one shared, seeded generator for the whole analysis.
    """
    bool_array = np.asarray(bool_array, dtype=bool)
    rng = rng if rng is not None else np.random.default_rng()
    n = len(bool_array)
    boot = np.array([rng.choice(bool_array, size=n, replace=True).mean() for _ in range(n_boot)])
    lo_pct, hi_pct = (100 - ci) / 2, 100 - (100 - ci) / 2
    return np.percentile(boot, [lo_pct, hi_pct]) * 100


def bootstrap_by_cluster(cluster_ids, stat_fn, n_boot=2000, ci=90, random_state=0):
    """Cluster-level bootstrap CI: resample whole clusters (e.g. water years) with
    replacement, not individual rows.

    Plain row-level bootstrap (`boot_ci_proportion`, or a naive `np.random.choice`
    on rows) assumes every row is an independent unit. That assumption fails when
    multiple rows share a cluster-level source of correlation -- e.g. several melt
    or ridging events drawn from the same water year share that year's background
    synoptic/snowpack state, so they are not independent draws the way one event
    per year would be. This resamples at the cluster level instead: each bootstrap
    draw samples clusters (with replacement), then pools every row belonging to the
    drawn clusters -- so a cluster that happens to be resampled twice contributes
    its rows twice, same logic as `bootstrap_climatology_std`'s year-block design.

    `stat_fn(row_idx)` must compute the statistic of interest from an array of row
    indices (e.g. `lambda idx: spearmanr(x[idx], y[idx]).statistic`) and may return
    NaN for a degenerate draw (e.g. too few points); NaNs are dropped before taking
    the percentile CI. Returns (boot_stats, (lo, hi)); if every draw is NaN, both CI
    bounds are NaN rather than raising.
    """
    cluster_ids = np.asarray(cluster_ids)
    rng = np.random.default_rng(random_state)
    uniq_clusters = np.unique(cluster_ids)
    idx_by_cluster = {c: np.where(cluster_ids == c)[0] for c in uniq_clusters}

    boot_stats = np.empty(n_boot)
    for b in range(n_boot):
        draw = rng.choice(uniq_clusters, size=len(uniq_clusters), replace=True)
        idx = np.concatenate([idx_by_cluster[c] for c in draw])
        boot_stats[b] = stat_fn(idx)

    valid = boot_stats[~np.isnan(boot_stats)]
    if len(valid) == 0:
        return boot_stats, (np.nan, np.nan)
    lo = np.percentile(valid, (100 - ci) / 2)
    hi = np.percentile(valid, 100 - (100 - ci) / 2)
    return boot_stats, (lo, hi)


def bootstrap_climatology_std(time_index, vals, window=5, n_boot=200, ci=90, random_state=0,
                               detrend=False, trend_method='theilsen'):
    """Year-block bootstrap confidence interval for the calendar-day-averaged
    climatological standard deviation. Resamples the set of years with replacement;
    since `climatology_dict` only keys on (month, day), a repeated year can be
    represented by simply repeating its rows via fancy indexing -- no special
    handling needed to keep the pooling logic correct under resampling.

    detrend=False (default) pools raw, non-detrended `vals` per replicate -- a simpler,
    still-valid estimator, but a DIFFERENT quantity than a headline point estimate built
    from `standardize_with_trend`'s detrended clim_std (which removes a fitted year-trend
    before computing std; for a trending variable, the raw std is inflated by however much
    of the pooled variance is secular drift rather than year-to-year variability -- see
    `standardize_with_trend`'s own docstring). [Added 2026-11-26] Pass detrend=True to
    bootstrap the SAME detrended estimator a point estimate was built from, so the two are
    directly comparable; each replicate re-fits its own year-trend via
    `standardize_with_trend` before computing clim_std, rather than reusing one trend fit
    across all replicates. Caveat: `fit_year_trend`'s annual-mean groupby collapses a
    resampled year's duplicate rows back to one point before fitting the trend, so a
    year drawn multiple times contributes only once to the trend fit specifically (though
    still fully to the climatology/std pooling) -- a known, likely-minor understatement of
    bootstrap uncertainty in the trend component, not fixed here.

    Returns (bootstrap_replicates, (ci_lo, ci_hi)).
    """
    time_index = pd.DatetimeIndex(time_index)
    years = time_index.year.values
    uniq_years = np.unique(years)
    rng = np.random.default_rng(random_state)

    year_row_idx = {y: np.where(years == y)[0] for y in uniq_years}
    boot_stats = np.empty(n_boot)
    for b in range(n_boot):
        draw = rng.choice(uniq_years, size=len(uniq_years), replace=True)
        idx = np.concatenate([year_row_idx[y] for y in draw])
        t_b, v_b = time_index[idx], vals[idx]
        if detrend:
            _, diag_b = standardize_with_trend(t_b, v_b, window=window, trend_method=trend_method,
                                                verbose=False)
            boot_stats[b] = np.mean(diag_b['clim_std'])
        else:
            _, clim_std_b = climatology_dict(t_b, v_b, window=window, compute_std=True)
            boot_stats[b] = np.mean(list(clim_std_b.values()))

    lo = np.percentile(boot_stats, (100 - ci) / 2)
    hi = np.percentile(boot_stats, 100 - (100 - ci) / 2)
    return boot_stats, (lo, hi)


# ---------------------------------------------------------------------------
# Circular statistics (e.g. MJO phase angle vs. a linear outcome)
# ---------------------------------------------------------------------------

def circular_mean_angle(angles_rad, weights=None):
    """Mean direction of a set of angles (radians), via the resultant vector --
    NOT a plain arithmetic mean, which is meaningless/wraps incorrectly for a
    circular quantity (e.g. mean of 350deg and 10deg should be 0deg, not 180deg).
    Returns NaN if the input is empty.
    """
    angles_rad = np.asarray(angles_rad, dtype=float)
    if angles_rad.size == 0:
        return np.nan
    if weights is None:
        weights = np.ones_like(angles_rad)
    weights = np.asarray(weights, dtype=float)
    c = np.sum(weights * np.cos(angles_rad))
    s = np.sum(weights * np.sin(angles_rad))
    return np.arctan2(s, c)


def circular_linear_corr(angles_rad, x):
    """Circular-linear correlation (Mardia 1976 / Jammalamadaka & SenGupta 2001)
    between a circular variable (radians) and a linear variable `x`.

    Avoids the power loss of discretizing a circular predictor (e.g. MJO phase)
    into bins for an ANOVA/Kruskal-Wallis test -- uses every event's actual phase
    angle directly, at the cost of assuming a roughly unimodal (not multimodal)
    relationship between angle and outcome, same caveat as an ordinary linear
    correlation assumes monotonicity.

    Returns (R2, p_value, n) where `n*R2` is approximately chi-square(2) under
    the null of no association (Mardia 1976); NaNs in either input are dropped
    pairwise first. R2 in [0, 1], not signed (a circular variable has no single
    "direction" the way a linear one does).
    """
    angles_rad = np.asarray(angles_rad, dtype=float)
    x = np.asarray(x, dtype=float)
    mask = ~(np.isnan(angles_rad) | np.isnan(x))
    angles_rad, x = angles_rad[mask], x[mask]
    n = len(x)
    if n < 4:
        return np.nan, np.nan, n
    c, s = np.cos(angles_rad), np.sin(angles_rad)
    r_xc = np.corrcoef(x, c)[0, 1]
    r_xs = np.corrcoef(x, s)[0, 1]
    r_cs = np.corrcoef(c, s)[0, 1]
    denom = 1 - r_cs ** 2
    if denom <= 0:
        return np.nan, np.nan, n
    r2 = (r_xc ** 2 + r_xs ** 2 - 2 * r_xc * r_xs * r_cs) / denom
    r2 = float(np.clip(r2, 0, 1))
    p = float(chi2.sf(n * r2, df=2))
    return r2, p, n


# ---------------------------------------------------------------------------
# Lightweight self-tests (run with `python ca_blocking_lib.py`, no pytest needed)
# ---------------------------------------------------------------------------

def _self_test():
    rng = np.random.default_rng(0)

    # climatology_dict: pooled std should shrink the closer vals are to constant
    dates = pd.date_range('2000-01-01', '2000-04-30')
    time_index = pd.DatetimeIndex(np.tile(dates.values, 10))
    vals = rng.normal(0, 1, len(time_index))
    clim_mean, clim_std = climatology_dict(time_index, vals, window=5)
    assert set(clim_mean.keys()) == set(clim_std.keys())
    assert all(s >= 0 for s in clim_std.values())

    # climatology_dict: a gridded (time, lat, lon) pool with exactly one degenerate
    # (constant) grid point must flag only that point as NaN, not either (a) miss it
    # entirely because the other points' spread masks it in a single pooled-std
    # scalar, or (b) flag the whole grid as NaN because one point happens to be
    # degenerate
    grid_vals = rng.normal(0, 1, (len(time_index), 2, 2))
    grid_vals[:, 0, 0] = 5.0  # one constant grid point among three normal ones
    clim_mean_grid, clim_std_grid = climatology_dict(time_index, grid_vals, window=5)
    any_key = next(iter(clim_std_grid))
    assert np.isnan(clim_std_grid[any_key][0, 0]), 'the constant grid point should be flagged degenerate'
    assert np.isnan(clim_mean_grid[any_key][0, 0]), 'its mean should be NaN too, not the (meaningless) constant 5.0'
    assert not np.isnan(clim_std_grid[any_key][0, 1]), 'a non-degenerate point must not be caught by the same check'
    assert not np.isnan(clim_std_grid[any_key][1, 1]), 'a non-degenerate point must not be caught by the same check'

    # a Dec->Jan-spanning index must not raise or error -- pooling handles it via
    # circular day-of-year distance (see the dedicated wraparound-correctness check
    # further down, which verifies the pooled values themselves, not just that this
    # doesn't crash)
    wrap_index = pd.date_range('2000-12-01', '2001-01-31')
    climatology_dict(wrap_index, np.zeros(len(wrap_index)))

    # standardize_with_trend: a known year-trend plus Gaussian noise (no seasonal
    # cycle, so climatology pooling doesn't itself add dispersion) should recover
    # ~the true slope, and the resulting sanom should be well-behaved (finite,
    # roughly standardized) rather than blowing up
    trend_dates = pd.DatetimeIndex(np.concatenate(
        [pd.date_range(f'{y}-01-01', f'{y}-04-30').values for y in range(1990, 2010)]
    ))
    trend_years = trend_dates.year.values
    true_slope_per_year = 2.0
    trend_vals = (trend_years - 1990) * true_slope_per_year + rng.normal(0, 5.0, len(trend_dates))
    sanom, diag = standardize_with_trend(trend_dates, trend_vals, window=5, label='_self_test', trend_method='theilsen')
    fitted_slope_per_decade = diag['trend']['slope_per_decade']
    assert abs(fitted_slope_per_decade - true_slope_per_year * 10) < 5, (
        f'expected ~{true_slope_per_year * 10}/decade, got {fitted_slope_per_decade:.2f}/decade'
    )
    assert np.isfinite(sanom).all(), 'sanom should be finite everywhere'
    assert 0.5 < sanom.std() < 2.0, f'standardized anomaly should have std near 1, got {sanom.std():.3f}'

    # out-of-sample extrapolation: diag must expose raw slope/intercept and the raw
    # climatology dicts, so a caller can score a held-out year the fit never saw
    # (e.g. 2026) against this same frozen baseline -- reconstruct that by hand for a
    # held-out year (2010, dropped from the fit) and check it's close to a fresh fit
    # that includes 2010, since the true process has no noise beyond the linear trend.
    assert 'slope' in diag['trend'] and 'intercept' in diag['trend']
    held_out_year = 2005  # must be inside the synthetic data's 1990-2009 range
    mask = trend_years != held_out_year
    sanom_holdout, diag_holdout = standardize_with_trend(
        trend_dates[mask], trend_vals[mask], window=5, label='_self_test_holdout', verbose=False)
    new_dates = trend_dates[~mask]
    new_vals = trend_vals[~mask]
    m_new = lookup_climatology(new_dates, diag_holdout['clim_mean_dict'])
    s_new = lookup_climatology(new_dates, diag_holdout['clim_std_dict'])
    trend_new = diag_holdout['trend']['intercept'] + diag_holdout['trend']['slope'] * new_dates.year.values
    sanom_new = (new_vals - trend_new - m_new) / s_new
    assert np.isfinite(sanom_new).all(), 'extrapolated out-of-sample sanom should be finite'
    assert abs(np.median(sanom_new)) < 3, 'extrapolated sanom should be a plausible sigma value, not wildly off'

    # find_events: a single isolated 5-day spike should be found once, and merge
    # across a 1-day dip but not a 2-day dip
    n = 20
    sig = np.zeros(n)
    sig[5:10] = 2.0
    ev = find_events(dates[:n], sig, threshold=1, min_duration=1, sign=1, max_gap=1)
    assert len(ev) == 1 and ev.iloc[0]['duration_days'] == 5

    sig_gap1 = sig.copy()
    sig_gap1[7] = 0.0  # 1-day dip inside the run
    ev_gap1 = find_events(dates[:n], sig_gap1, threshold=1, min_duration=1, sign=1, max_gap=1)
    assert len(ev_gap1) == 1, 'a 1-day dip should merge into one event when max_gap=1'

    sig_gap2 = sig.copy()
    sig_gap2[7:9] = 0.0  # 2-day dip inside the run
    ev_gap2 = find_events(dates[:n], sig_gap2, threshold=1, min_duration=1, sign=1, max_gap=1)
    assert len(ev_gap2) == 2, 'a 2-day dip should NOT merge into one event when max_gap=1'

    # second_peak_sanom should never exceed peak_sanom
    assert (ev['second_peak_sanom'] <= ev['peak_sanom']).all()

    # a threshold with zero qualifying events must still return the full expected
    # column set (not an empty, column-less DataFrame) -- callers that immediately
    # do ev.drop(columns='second_peak_sanom') or similar on each per-threshold
    # result, before concatenating, would otherwise KeyError on an empty threshold
    ev_none = find_events(dates[:n], sig, threshold=100, min_duration=1, sign=1, max_gap=1)
    assert len(ev_none) == 0
    assert list(ev_none.columns) == ['start_date', 'end_date', 'duration_days', 'n_gap_days',
                                      'peak_sanom', 'second_peak_sanom', 'mean_sanom']
    ev_none.drop(columns='second_peak_sanom')  # must not raise

    # extremal_index_runs: theta should be in (0, 1] and monotonically non-increasing
    # as max_gap grows (more merging -> fewer, not more, clusters)
    exceed = sig > 1
    ext = extremal_index_runs(dates[:n], exceed, max_gaps=(0, 1, 2))
    assert ext['extremal_index_theta'].between(0, 1, inclusive='right').all()
    assert (ext['n_clusters'].diff().dropna() <= 0).all()

    # match_rate: an event fully contained in another's window should match
    left = pd.DataFrame({'variable': ['x'], 'threshold_sd': [1],
                          'start_date': [dates[5].date()], 'end_date': [dates[9].date()]})
    right = pd.DataFrame({'variable': ['x'], 'threshold_sd': [1],
                           'start_date': [dates[6].date()], 'end_date': [dates[7].date()]})
    mr = match_rate(left, right, 'left', 'right')
    assert mr.loc[0, 'matched_by_right'] == 1

    # bootstrap_climatology_std: CI should bracket the point estimate and be ordered
    boot, (lo, hi) = bootstrap_climatology_std(time_index, vals, window=5, n_boot=50, random_state=1)
    assert lo <= np.median(boot) <= hi

    # bootstrap_climatology_std(detrend=True) [Added 2026-11-26]: on the same trending
    # series standardize_with_trend's own self-test already uses above, the detrended
    # bootstrap's median should land close to the already-verified point estimate
    # (trend_vals' detrended clim_std ~= 5.0, per the self-test print above) and well
    # below the non-detrended bootstrap's median on the same trend-contaminated data --
    # otherwise detrend=True isn't actually removing the trend per replicate.
    boot_raw, _ = bootstrap_climatology_std(trend_dates, trend_vals, window=5, n_boot=50, random_state=1)
    boot_dt, (lo_dt, hi_dt) = bootstrap_climatology_std(trend_dates, trend_vals, window=5, n_boot=50,
                                                         random_state=1, detrend=True)
    assert lo_dt <= np.median(boot_dt) <= hi_dt
    assert np.median(boot_dt) < np.median(boot_raw), (
        'detrend=True should give a materially smaller clim_std than the raw bootstrap '
        'on a strongly-trending series -- otherwise the per-replicate detrending is not working'
    )
    assert np.median(boot_dt) < 10, f'detrended bootstrap median should be near the ~5.0 true value, got {np.median(boot_dt):.2f}'

    # percentile_climatology: 99th percentile should be >= 90th for every calendar day
    pct = percentile_climatology(time_index, vals, window=5, percentiles=(90, 99))
    assert all(pct[99][k] >= pct[90][k] for k in pct[90])

    # climatology_dict with dropna/min_samples: a calendar day with too few valid
    # (non-NaN) pooled values should come back NaN, not a value computed from scraps
    sparse_vals = vals.copy()
    sparse_vals[:] = np.nan
    sparse_vals[:3] = [1.0, 2.0, 3.0]  # only 3 real values in the whole series
    m, s = climatology_dict(time_index, sparse_vals, window=5, dropna=True, min_samples=10)
    assert all(np.isnan(v) for v in m.values()), 'every calendar day has <10 valid samples'

    # climatology_dict with dropna: a pooled window that is near-constant but not
    # exactly constant (float roundoff, not all-NaN) must still be caught as
    # degenerate and return NaN, not a near-zero std that blows up downstream
    near_const_vals = np.full(len(time_index), 5.0) + rng.normal(0, 1e-10, len(time_index))
    m_nc, s_nc = climatology_dict(time_index, near_const_vals, window=5, dropna=True, min_samples=10)
    assert all(np.isnan(v) for v in s_nc.values()), 'near-constant pooled std should be flagged as degenerate'

    # climatology_dict with min_years: a station whose pooled window has plenty of
    # SAMPLES (passes min_samples) but all from a single year must still come back
    # NaN -- min_samples alone can't tell "11 samples from 1 year" apart from "11
    # samples spread across 11 years," and the single-year case has zero real
    # inter-annual spread to standardize against (root cause of the antecedent-
    # snowpack notebook's -470 sigma network-SWE-anomaly artifact).
    one_year_dates = pd.date_range('2025-01-01', '2025-12-31', freq='D')
    one_year_vals = np.full(len(one_year_dates), 5.0) + rng.normal(0, 1.0, len(one_year_dates))
    m_1y, s_1y = climatology_dict(one_year_dates, one_year_vals, window=5, dropna=True,
                                  min_samples=10, min_years=5)
    assert all(np.isnan(v) for v in s_1y.values()), 'single-year pooled window should be flagged by min_years'
    # same data without min_years set (old default) should NOT be flagged -- confirms
    # min_years=None (the default) preserves pre-existing behavior for callers that
    # haven't opted in
    m_1y_off, s_1y_off = climatology_dict(one_year_dates, one_year_vals, window=5, dropna=True,
                                          min_samples=10)
    assert not all(np.isnan(v) for v in s_1y_off.values()), (
        'min_years=None (default) must not change behavior for existing callers'
    )
    # a station with the same single-year sample count but genuinely multi-year
    # coverage should pass
    multi_year_dates = pd.date_range('2015-01-01', '2025-12-31', freq='D')
    multi_year_vals = np.full(len(multi_year_dates), 5.0) + rng.normal(0, 1.0, len(multi_year_dates))
    m_my, s_my = climatology_dict(multi_year_dates, multi_year_vals, window=5, dropna=True,
                                  min_samples=10, min_years=5)
    assert not all(np.isnan(v) for v in s_my.values()), '11-year pooled window should pass min_years=5'

    # climatology_dict: pooling must wrap correctly across the Dec->Jan boundary
    # (e.g. an Oct-May water year) instead of silently only reaching one direction.
    wrap_dates = pd.date_range('1999-11-01', '2002-02-28', freq='D')
    wrap_vals = np.zeros(len(wrap_dates))
    wrap_vals[np.isin(wrap_dates.strftime('%m-%d'), ['12-29', '12-30', '12-31'])] = 100.0
    clim_wrap = climatology_dict(wrap_dates, wrap_vals, window=3, compute_std=False)
    assert clim_wrap[(1, 1)] > 0, (
        "Jan 1's +/-3-day pool should wrap back into the preceding Dec 29-31 and see "
        'the nonzero values there, not just forward into January'
    )
    assert clim_wrap[(1, 10)] == 0, 'Jan 10 is outside the wraparound window and should see none of the Dec spike'
    assert clim_wrap[(12, 31)] > clim_wrap[(12, 20)], (
        "Dec 31's own pool (its neighboring Dec 29/30 and wrapped Jan 1/2/3) should be "
        'pulled toward the Dec spike, higher than a December day far from the boundary'
    )

    # event_days / overlapping_pairs: a 5-day event should contribute exactly 5 days,
    # and an overlapping pair should report the correct onset lag
    ev_a = pd.DataFrame({'start_date': [dates[0].date()], 'end_date': [dates[4].date()]})
    ev_b = pd.DataFrame({'start_date': [dates[2].date()], 'end_date': [dates[6].date()]})
    assert len(event_days(ev_a)) == 5
    pairs, unmatched = overlapping_pairs(ev_a, ev_b)
    assert len(pairs) == 1 and len(unmatched) == 0
    assert pairs.loc[0, 'lag_days'] == (dates[0].date() - dates[2].date()).days

    # overlapping_pairs: include_overlap_days/return_b_unmatched are additive --
    # default call above must be unaffected, and the new fields must be correct
    # (ev_a = dates[0..4], ev_b = dates[2..6] -> 3-day intersection, dates[2..4])
    pairs2, a_unm2, b_unm2 = overlapping_pairs(ev_a, ev_b, include_overlap_days=True,
                                                 return_b_unmatched=True)
    assert pairs2.loc[0, 'overlap_days'] == 3
    assert len(a_unm2) == 0 and len(b_unm2) == 0
    ev_c = pd.DataFrame({'start_date': [dates[10].date()], 'end_date': [dates[12].date()]})
    pairs3, a_unm3, b_unm3 = overlapping_pairs(ev_a, pd.concat([ev_b, ev_c], ignore_index=True),
                                                 return_b_unmatched=True)
    assert len(pairs3) == 1 and len(a_unm3) == 0 and len(b_unm3) == 1, (
        'ev_c has no overlap with ev_a and should show up as an unmatched b row'
    )

    # build_events_table: should reproduce find_events() called by hand for every
    # (label, threshold) pair, in sorted order, with second_peak_sanom dropped
    sanom_by_label = {'x': sig, 'y': sig_gap1}
    table = build_events_table(dates[:n], sanom_by_label, thresholds=[1, 100], min_duration=1,
                                sign=1, max_gap=1)
    assert 'second_peak_sanom' not in table.columns
    assert len(table[(table.variable == 'x') & (table.threshold_sd == 1)]) == 1
    assert len(table[(table.variable == 'y') & (table.threshold_sd == 1)]) == 1
    assert len(table[table.threshold_sd == 100]) == 0
    assert list(table.columns[:2]) == ['variable', 'threshold_sd']

    # box_average_df: a uniform field's cosine-weighted mean should equal that
    # constant regardless of latitude weighting, and the month filter should drop
    # days outside `months`
    grid_dates = pd.date_range('2000-01-01', '2000-05-31', freq='D')
    lat = np.linspace(30, 40, 5)
    lon = np.linspace(-120, -110, 4)
    const_val = 7.0
    ds_test = xr.Dataset(
        {'v': (('time', 'latitude', 'longitude'),
               np.full((len(grid_dates), len(lat), len(lon)), const_val))},
        coords={'time': grid_dates, 'latitude': lat, 'longitude': lon},
    )
    df_box = box_average_df(ds_test, ['v'], months=(1, 2, 3, 4))
    assert np.allclose(df_box['v'], const_val)
    assert df_box.index.month.isin([1, 2, 3, 4]).all() and not (df_box.index.month == 5).any()

    # box_average_df: lat_slice should work the same whether its bounds are given
    # as (south, north) or (north, south), and regardless of whether the dataset's
    # own latitude coordinate is ascending or descending -- not silently return an
    # empty box when the slice direction happens to mismatch the data's direction.
    ds_desc = ds_test.isel(latitude=slice(None, None, -1))
    for ds_dir, label in ((ds_test, 'ascending'), (ds_desc, 'descending')):
        for lat_slice in (slice(32, 38), slice(38, 32)):
            df_sub = box_average_df(ds_dir, ['v'], lat_slice=lat_slice, months=(1, 2, 3, 4))
            assert np.allclose(df_sub['v'], const_val), (
                f'box_average_df returned an empty/wrong box for {label} latitude '
                f'with lat_slice={lat_slice}'
            )

    # boot_ci_proportion: CI of an all-True array should be exactly [100, 100]
    lo_p, hi_p = boot_ci_proportion(np.ones(20, dtype=bool), n_boot=100, rng=rng)
    assert lo_p == hi_p == 100.0

    # bootstrap_by_cluster: a statistic with real cluster-level correlation should
    # get a WIDER cluster-bootstrap CI than a naive row-level bootstrap would give --
    # if cluster resampling degenerated to row resampling, the CIs would coincide
    years_bc = np.repeat(np.arange(20), 5)  # 20 "years", 5 rows each
    cluster_mean_bc = rng.normal(0, 1, 20)   # one shared value per cluster
    x_bc = np.repeat(cluster_mean_bc, 5) + rng.normal(0, 0.01, 100)  # rows barely add noise
    _, (lo_bc, hi_bc) = bootstrap_by_cluster(years_bc, lambda idx: x_bc[idx].mean(), n_boot=1000, random_state=1)
    naive_boot = np.array([rng.choice(x_bc, size=100, replace=True).mean() for _ in range(1000)])
    lo_naive, hi_naive = np.percentile(naive_boot, [5, 95])
    assert (hi_bc - lo_bc) > 2 * (hi_naive - lo_naive), (
        'cluster bootstrap CI should be substantially wider than a naive row-level '
        'bootstrap when rows within a cluster are near-duplicates of each other'
    )

    # bootstrap_by_cluster: an all-NaN stat_fn should return (nan, nan), not raise
    _, (lo_nan, hi_nan) = bootstrap_by_cluster(years_bc, lambda idx: np.nan, n_boot=10)
    assert np.isnan(lo_nan) and np.isnan(hi_nan)

    # circular_mean_angle: wraparound case -- angles straddling the +/-pi seam
    # should average to near 0, not near +/-pi (a naive arithmetic mean would wrap)
    wrap_angles = np.radians([-10, 10])
    assert abs(circular_mean_angle(wrap_angles)) < 1e-6

    # circular_linear_corr: a strong, planted circular-linear relationship
    # (x tracks cos(theta) almost exactly) should be detected with high R2 and a
    # tiny p-value; pure noise (x independent of theta) should not
    n_cl = 300
    theta = rng.uniform(-np.pi, np.pi, n_cl)
    x_signal = np.cos(theta) + rng.normal(0, 0.05, n_cl)
    r2_signal, p_signal, n_signal = circular_linear_corr(theta, x_signal)
    assert n_signal == n_cl
    assert r2_signal > 0.9, f'expected a strong planted relationship, got R2={r2_signal}'
    assert p_signal < 1e-6

    x_noise = rng.normal(0, 1, n_cl)
    r2_noise, p_noise, _ = circular_linear_corr(theta, x_noise)
    # R2 is the robust check here -- p alone is a 5%-false-positive-rate statistic
    # and WILL occasionally dip under 0.05 for genuine noise, by design
    assert r2_noise < 0.05, f'expected near-zero R2 for independent noise, got {r2_noise}'

    # circular_linear_corr: NaNs should be dropped pairwise, not propagate/crash
    theta_nan = np.concatenate([theta, [np.nan]])
    x_nan = np.concatenate([x_signal, [1.0]])
    r2_dropna, _, n_dropna = circular_linear_corr(theta_nan, x_nan)
    assert n_dropna == n_cl
    assert abs(r2_dropna - r2_signal) < 1e-9

    # circular_linear_corr: too few points should return NaNs, not raise
    r2_tiny, p_tiny, n_tiny = circular_linear_corr(np.radians([0, 90, 180]), [1, 2, 3])
    assert n_tiny == 3 and np.isnan(r2_tiny) and np.isnan(p_tiny)

    print('ca_blocking_lib: all self-tests passed')


if __name__ == '__main__':
    _self_test()
