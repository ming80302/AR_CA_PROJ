#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# H1 open item: MONTHLY ABSOLUTE rapid-melt MAGNITUDE + SWE-AVAILABLE distribution.
#
# Every H1 seasonal result so far is about ATTRIBUTION, not MAGNITUDE:
#   - the rapid-melt event catalog (ca_snotel_snowmelt_events) is anomaly/SD-based
#     (>=30% of Sierra stations >=1 SD below their own per-calendar-day normal decline
#     for >=5 days) -- it flags how UNUSUAL a decline is, not how much SWE is lost;
#   - the energy-balance closure residual peaks in April -- but that marks where a
#     temperature index FAILS, not where the most / most-rapid / most-consequential
#     SWE loss actually happens.
# So "the seasonal optimum is April" has never been checked as a magnitude claim.
# This script computes it: for each rapid-melt event, the ABSOLUTE network-mean SWE
# loss (mm) and the SWE AVAILABLE at onset ("you can't lose what isn't there"), then
# the monthly distributions of magnitude, rate, availability, and fractional depletion.
#
# Magnitude pipeline matches the closure test's observed_dswe_mm exactly (combined
# Sierra SWE matrix, daily sensors, Sierra box, network-mean over stations with
# >=25 mm SWE at onset) so the numbers are commensurable with the rest of H1.
#
# Usage:  python monthly_melt_magnitude.py
# Output: research_review/monthly_melt_magnitude.csv  +  printed verdict.

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kruskal

DATA = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
OUT_CSV = Path('research_review/monthly_melt_magnitude.csv')
MIN_SWE_MM = 25.0
SIERRA_LAT_S, SIERRA_LAT_N = 34.5, 40.0
SIERRA_LON_W, SIERRA_LON_E = -121.0, -116.5
MONTH_NAME = {1: 'Jan', 2: 'Feb', 3: 'Mar', 4: 'Apr', 5: 'May'}


def build_swe():
    stations = pd.read_csv(DATA / 'combined_sierra_stations.csv')
    swe_long = pd.read_csv(DATA / 'combined_sierra_swe_wy1990-2026.csv', parse_dates=['date'])
    swe_long = swe_long[swe_long.duration == 'D'].drop(columns=['duration'])
    mask = (stations.latitude.between(SIERRA_LAT_S, SIERRA_LAT_N) &
            stations.longitude.between(SIERRA_LON_W, SIERRA_LON_E))
    ids = set(stations.loc[mask, 'station_id'])
    swe_long = swe_long[swe_long.station_id.isin(ids)]
    swe_long = swe_long.groupby(['station_id', 'date'], as_index=False)['swe_mm'].mean()
    swe = swe_long.pivot(index='date', columns='station_id', values='swe_mm').sort_index()
    return swe.reindex(pd.date_range(swe.index.min(), swe.index.max(), freq='D'))


def main():
    swe = build_swe()
    melt = pd.read_csv(DATA / 'ca_snotel_snowmelt_events_wy1990-2025.csv',
                       parse_dates=['start_date', 'end_date'])

    rows = []
    for r in melt.itertuples():
        t0, t1 = pd.Timestamp(r.start_date), pd.Timestamp(r.end_date)
        if t0 not in swe.index or t1 not in swe.index:
            continue
        q = swe.loc[t0] >= MIN_SWE_MM                       # qualifying = enough snow to lose
        avail = swe.loc[t0][q].dropna()
        loss = (swe.loc[t0][q] - swe.loc[t1][q]).dropna()
        if not len(loss):
            continue
        mag = loss.mean()
        swe_avail = avail.reindex(loss.index).mean()
        dur = r.duration_days
        rows.append(dict(
            start=t0.date(), month=t0.month, duration=dur,
            mag_mm=mag, rate_mm_day=mag / dur if dur else np.nan,
            swe_avail_mm=swe_avail, frac_depl=mag / swe_avail if swe_avail else np.nan,
            n_stations=len(loss), peak_frac=r.peak_frac,
        ))
    d = pd.DataFrame(rows)
    OUT_CSV.parent.mkdir(exist_ok=True)
    d.round(3).to_csv(OUT_CSV, index=False)

    print('=== H1: monthly ABSOLUTE rapid-melt magnitude + SWE-available '
          f'(n={len(d)} network rapid-melt events, 1990-2025) ===')
    print('   (magnitude = network-mean SWE loss over >=25mm stations, same pipeline as the closure test)\n')

    # per-month distributions
    def q(s, p): return np.nanpercentile(s, p) if len(s) else np.nan
    hdr = f'{"month":5s} {"n":>3s} {"mag_median":>10s} {"mag_IQR":>14s} {"mag_max":>8s} ' \
          f'{"rate_med":>8s} {"avail_med":>9s} {"fdepl_med":>9s} {"TOTAL_mag":>9s}'
    print(hdr)
    for m in (1, 2, 3, 4, 5):
        g = d[d.month == m]
        if not len(g):
            continue
        mm = g.mag_mm.values
        print(f'{MONTH_NAME[m]:5s} {len(g):3d} {np.median(mm):10.1f} '
              f'[{q(mm,25):5.1f},{q(mm,75):5.1f}] {np.max(mm):8.1f} '
              f'{g.rate_mm_day.median():8.1f} {g.swe_avail_mm.median():9.1f} '
              f'{g.frac_depl.median():9.2f} {mm.sum():9.0f}')

    # Feb/Mar/Apr tests (the H1 focus months)
    print('\nFeb/Mar/Apr Kruskal-Wallis (are the monthly distributions different?):')
    for col, lab in [('mag_mm', 'absolute magnitude'), ('rate_mm_day', 'melt rate'),
                     ('swe_avail_mm', 'SWE available'), ('frac_depl', 'fractional depletion')]:
        groups = [d.loc[d.month == m, col].dropna().values for m in (2, 3, 4)]
        if all(len(x) >= 2 for x in groups):
            H, p = kruskal(*groups)
            meds = {MONTH_NAME[m]: np.median(d.loc[d.month == m, col].dropna()) for m in (2, 3, 4)}
            print(f'   {lab:22s}: Feb={meds["Feb"]:7.1f}  Mar={meds["Mar"]:7.1f}  Apr={meds["Apr"]:7.1f}'
                  f'   KW p={p:.3f}')

    # climatological SWE-available envelope (independent of events): monthly network-mean SWE
    print('\nClimatological SWE-available envelope (network-mean SWE by month, 1990-2025, >=25mm cells):')
    swe_m = swe.copy()
    swe_m = swe_m.where(swe_m >= MIN_SWE_MM)
    monthly = swe_m.stack().groupby(swe_m.stack().index.get_level_values(0).month).median()
    for m in (1, 2, 3, 4, 5):
        if m in monthly.index:
            print(f'   {MONTH_NAME[m]}: median station SWE = {monthly[m]:6.0f} mm')
    peak_month = MONTH_NAME[int(monthly.reindex([1,2,3,4,5]).idxmax())]

    # --- which month wins each sense? ---
    by_mag_total = d.groupby('month').mag_mm.sum()
    by_mag_med = d.groupby('month').mag_mm.median()
    by_rate = d.groupby('month').rate_mm_day.median()
    by_fdepl = d.groupby('month').frac_depl.median()
    win_total = MONTH_NAME[int(by_mag_total.idxmax())]
    win_med = MONTH_NAME[int(by_mag_med.idxmax())]
    win_rate = MONTH_NAME[int(by_rate.idxmax())]
    win_fdepl = MONTH_NAME[int(by_fdepl.idxmax())]

    print('\n--- VERDICT ---')
    print(f'  Attribution optimum (where a temperature index fails)   = April (closure residual).')
    print(f'  Magnitude optima (where SWE loss is actually largest):')
    print(f'     most TOTAL rapid-melt SWE lost per month  -> {win_total}')
    print(f'     largest per-event magnitude (median)       -> {win_med}')
    print(f'     fastest melt rate (median mm/day)          -> {win_rate}')
    print(f'     deepest fractional depletion (median)      -> {win_fdepl}')
    print(f'  SWE-available envelope peaks in {peak_month} -- availability caps how much any month can lose.')
    if win_total != 'Apr' or win_med != 'Apr':
        print(f'  => "optimum is April" is an ATTRIBUTION statement, NOT a magnitude one: the largest/')
        print(f'     most-total absolute rapid-melt loss does NOT fall in April. The closure residual marks')
        print(f'     where temperature-index attribution breaks down, which is a different quantity from')
        print(f'     where the most consequential SWE loss occurs.')
    else:
        print(f'  => April is the optimum in BOTH attribution and magnitude senses.')
    print('\n  CAVEATS: magnitude is a network-mean over qualifying stations (dilutes with the non-declining')
    print('  majority on a >=30%-network event, so it UNDER-states the actively-melting subset); n is small')
    print('  per month and stations are spatially clustered (not independent), so read distributions not')
    print('  p-values; absolute magnitude depends on station elevation/coverage mix. "Most consequential"')
    print('  also needs the recovery analysis (later loss less recoverable) -- a separate H1 item.')
    print(f'\nwrote {OUT_CSV}')


if __name__ == '__main__':
    main()
