#!/usr/bin/env python
"""P3-#10 robustness check: is March 2026's Z500 ridging-spell DURATION record
(the "~19 days, 100th percentile" claim in march2026_anomaly_brief.html) an
artifact of where the detection threshold and merge-gap sit?

Reuses the operational pipeline verbatim (ca_blocking_lib.box_average_df /
standardize_with_trend / find_events) and the same frozen-1990-2025 /
extrapolated-2026 OOS scoring as CA_z500_t700_blocking_events_detrend_5day.ipynb.
Only the detection THRESHOLD (sigma) and MAX_GAP (tolerated sub-threshold days)
are swept; min_duration=5, sign=+1, clim_window=5 are held at their operational
values. For each (threshold, max_gap) it recomputes:
  - march_dur  : the longest 2026 Z500 ridging event overlapping March
  - hist_max   : the longest 1990-2025 Z500 ridging event (the value March beats)
  - rank1      : march_dur > hist_max  (the "100th percentile" claim)
  - pct_below  : % of historical events shorter than March
Output: a table to stdout + research_review/duration_robustness_threshold_gap.csv
"""
import os, sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ca_blocking_lib as lib

DATA_DIR = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
YEARS = list(range(1990, 2026))        # 1990-2025; 2026 scored OOS below
CLIM_WINDOW = 5
MIN_DURATION = 5                        # operational, held fixed
SIGN = 1                                # ridging
COL = 'z500'
THRESHOLDS = [0.5, 0.75, 1.0, 1.25, 1.5]   # operational = 1.0; sweep +/-0.5
GAPS = [0, 1, 2, 3]                         # operational = 1
OUT_CSV = Path(os.path.dirname(os.path.abspath(__file__))).parent / 'research_review' / 'duration_robustness_threshold_gap.csv'


def build_series():
    ds = lib.open_yearly_dataset([DATA_DIR / f'z500_t700_ca_{y}.nc' for y in YEARS])
    df = lib.box_average_df(ds, ['z500', 't700'])
    sanom, diag = lib.standardize_with_trend(df.index, df[COL].values, window=CLIM_WINDOW, label=COL, verbose=False)
    df[f'{COL}_sanom'] = sanom

    ds26 = lib.open_yearly_dataset([DATA_DIR / 'z500_t700_ca_2026.nc'])
    df26 = lib.box_average_df(ds26, ['z500', 't700'])
    cm = lib.lookup_climatology(df26.index, diag['clim_mean_dict'])
    cs = lib.lookup_climatology(df26.index, diag['clim_std_dict'])
    trend26 = diag['trend']['intercept'] + diag['trend']['slope'] * 2026   # one point beyond the fit
    df26[f'{COL}_sanom'] = (df26[COL] - (cm + trend26)) / cs
    return df, df26


def march_event(ev26):
    """Longest 2026 Z500 event overlapping March (fallback: longest 2026 event)."""
    if not len(ev26):
        return 0, 'none'
    s = pd.to_datetime(ev26.start_date); e = pd.to_datetime(ev26.end_date)
    mar = ev26[(e >= pd.Timestamp('2026-03-01')) & (s <= pd.Timestamp('2026-03-31'))]
    pick = (mar if len(mar) else ev26).sort_values('duration_days').iloc[-1]
    return int(pick.duration_days), f'{pick.start_date}..{pick.end_date}'


def main():
    df, df26 = build_series()
    rows = []
    for thr in THRESHOLDS:
        for gap in GAPS:
            hist = lib.find_events(df.index, df[f'{COL}_sanom'].values, threshold=thr,
                                   min_duration=MIN_DURATION, sign=SIGN, max_gap=gap)
            ev26 = lib.find_events(df26.index, df26[f'{COL}_sanom'].values, threshold=thr,
                                   min_duration=MIN_DURATION, sign=SIGN, max_gap=gap)
            march_dur, span = march_event(ev26)
            hist_max = int(hist.duration_days.max()) if len(hist) else 0
            n_hist = len(hist)
            n_ge = int((hist.duration_days >= march_dur).sum()) if len(hist) else 0
            pct = round(100.0 * float((hist.duration_days < march_dur).mean()), 1) if len(hist) else float('nan')
            rows.append(dict(threshold=thr, max_gap=gap, march_dur=march_dur, march_span=span,
                             hist_max=hist_max, n_hist=n_hist, n_hist_ge_march=n_ge,
                             pct_below=pct, rank1=bool(march_dur > hist_max)))
    out = pd.DataFrame(rows)
    pd.set_option('display.width', 160)
    print(out.to_string(index=False))

    # smoke check against the brief's operational numbers
    op = out[(out.threshold == 1.0) & (out.max_gap == 1)].iloc[0]
    print(f'\n[smoke] operational (thr=1.0, gap=1): march_dur={op.march_dur} '
          f'({op.march_span}), hist_max={op.hist_max}, rank1={op.rank1}')
    print(f'[summary] rank-1 holds in {int(out.rank1.sum())}/{len(out)} of the swept cells; '
          f'fails in: {list(zip(out[~out.rank1].threshold, out[~out.rank1].max_gap)) or "none"}')
    OUT_CSV.parent.mkdir(exist_ok=True)
    out.to_csv(OUT_CSV, index=False)
    print(f'\nwrote {OUT_CSV}')


if __name__ == '__main__':
    main()
