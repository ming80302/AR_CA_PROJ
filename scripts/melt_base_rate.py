"""Monthly melt-event base-rate check (H1; h1_2 review #2, 2026-12-20).

Tests whether the 88%->38% Feb-Mar/Apr match-rate collapse is a base-rate
artifact (a ripe April pack ablates constantly, so the >=30%-network melt
detector trips often regardless of synoptics) rather than "April needs less
dynamics."

Result [refreshed 2026-12-21, n=38 catalog]: melt-event base rate rises ~4x
Feb->Apr (melt-day fraction 0.043 -> 0.091 -> 0.163) while heat-wave-day fraction
DECLINES (0.086 -> 0.066); day-level melt-ridge overlap falls 48% -> 45% -> 26%,
mirroring the event match-rate. The gradient is the expected signature of base rates, not dynamical
necessity. (Approximates "match" as same-day overlap; the exact match test uses a
lag/window, but the base-rate pattern is definition-independent.)

Run: python scripts/melt_base_rate.py   (local CSVs only)
"""
import calendar
import pandas as pd

D = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking'
MONTHS = {2: 'Feb', 3: 'Mar', 4: 'Apr'}
YEARS = range(1990, 2026)


def event_days(df):
    days = set()
    for r in df.itertuples():
        for d in pd.date_range(r.start_date, r.end_date):
            days.add(d.date())
    return {d for d in days if d.year in YEARS and d.month in MONTHS}


def main():
    melt = pd.read_csv(f'{D}/ca_snotel_snowmelt_events_wy1990-2025.csv',
                       parse_dates=['start_date', 'end_date'])
    hw = pd.read_csv(f'{D}/ca_z500_t700_events_1990-2025_detrended_mindur5.csv',
                     parse_dates=['start_date', 'end_date'])
    hw = hw[(hw.variable == '500 hPa height (ridging)') & (hw.threshold_sd == 1)]

    melt_days, hw_days = event_days(melt), event_days(hw)
    tot = {m: sum(calendar.monthrange(y, m)[1] for y in YEARS) for m in MONTHS}
    starts = (melt[melt.start_date.dt.year.isin(YEARS) & melt.start_date.dt.month.isin(MONTHS)]
              .start_date.dt.month.value_counts())

    print(f'{"mon":>4} {"tot_d":>6} {"evts":>4} {"melt_day_frac":>13} '
          f'{"hw_day_frac":>11} {"melt∩hw_overlap":>15}')
    for m in MONTHS:
        md = [d for d in melt_days if d.month == m]
        hd = {d for d in hw_days if d.month == m}
        overlap = sum(1 for d in md if d in hd) / max(len(md), 1)
        print(f'{MONTHS[m]:>4} {tot[m]:>6} {int(starts.get(m,0)):>4} '
              f'{len(md)/tot[m]:>13.3f} {len(hd)/tot[m]:>11.3f} {overlap:>14.0%}')
    print('\nmelt base rate rises ~4x Feb->Apr while heat-wave days decline -> the '
          'match-rate collapse is largely a base-rate artifact, not "less dynamics needed."')


if __name__ == '__main__':
    main()
