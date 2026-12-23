#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# P3 item 11 -- SSRD-INDEPENDENT radiative / surface-energy cross-check.
#
# The March-2026 brief calls the event "radiatively ordinary" on SSRD alone
# (episode-mean ~55th pct) while flagging two gaps: (a) SSRD is the one field
# project policy (CLAUDE.md Sec 6) says not to trust, and (b) the melt-relevant
# downward-longwave + sensible-heat pathway is UNTESTED. This script closes both by
# running CA_snowmelt_2026_event_placement.ipynb's EXACT percentile framework on:
#
#   SOLAR ENVELOPE (SSRD-independent -- answers "was incoming solar ordinary?"):
#     tisr  TOA incident solar  -- near-astronomical, immune to the ERA5 cloud-SW bias
#     ssrdc clear-sky surface SW -- surface solar envelope with no cloud retrieval
#   MELT PATHWAY (brief's untested channel -- answers "did the ridge deliver melt
#   energy some other way?"):
#     strd  downward longwave   -- a warm/moist column radiates more LW to the snow
#     sshf  sensible heat        -- warm-air advection, turbulent transfer to snow
#     (slhf, strdc, tcc also reported for context)
#   and reproduces SSRD itself as a pipeline self-check (should match the notebook).
#
# Methodology is byte-aligned with the notebook so results are directly comparable:
#   - reference set: historical Z500 & T700 ridging episodes 1990-2025, threshold_sd=1,
#     January dropped (ca_z500_t700_events_1990-2025_detrended_mindur5.csv)
#   - per-field daily Sierra-box series, accumu J/m^2 -> MJ/m^2/day; frozen 1990-2025
#     5-day (+/-5) climatology (no detrend, no std); anomaly = value - clim
#   - per episode: window-MEAN anomaly and window-PEAK-day anomaly over [start,end]
#   - 2026 placement: window-mean + peak over the 2026 z500/t700 episode windows,
#     percentile vs the historical catalog; plus a duration-RESIDUAL placement
#     (regress mean anomaly on duration, locate 2026 on the residual) because 2026's
#     19-day window is the longest on record and a long window dilutes a mean anomaly.
#   - solar-envelope fields additionally get a RAW (absolute, non-anomaly) percentile,
#     since the physical point there is the seasonal/astronomical envelope itself.
#
# Usage:  python radiative_crosscheck_sierra.py
# Output: research_review/radiative_crosscheck_sierra.csv  +  printed summary.

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.stats import percentileofscore
import statsmodels.api as sm

sys.path.insert(0, str(Path.cwd() / 'scripts'))
import ca_blocking_lib as lib

DATA_DIR = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
OUT_CSV = Path('research_review/radiative_crosscheck_sierra.csv')
YEARS = list(range(1990, 2026))      # 1990-2025 frozen baseline (2026 out-of-sample)
CLIM_WINDOW = 5
ANALYSIS_MONTHS = [1, 2, 3, 4]       # same as the placement notebook

# 2026 episode windows -- read directly from CA_z500_t700_blocking_events_detrend_5day.ipynb
# Section 8, same values the placement notebook uses (not re-derived).
EVENT_2026 = {
    'z500': {'duration_days': 19, 'mean_sanom': 1.825843,
             'start_date': pd.Timestamp('2026-03-11').date(), 'end_date': pd.Timestamp('2026-03-29').date()},
    't700': {'duration_days': 19, 'mean_sanom': 2.219474,
             'start_date': pd.Timestamp('2026-03-12').date(), 'end_date': pd.Timestamp('2026-03-30').date()},
}

# field -> (source file stem, in-file var, MJ divisor, is_solar_envelope, note)
# divisor 1e6 converts accumulated J/m^2/day to MJ/m^2/day; tcc is a fraction (div 1).
FIELDS = [
    ('ssrd',  'ssrd_sierra',           'ssrd',  1e6, True,  'surface SW down (SELF-CHECK vs notebook; policy: do not trust)'),
    ('tisr',  'surface_energy_sierra', 'tisr',  1e6, True,  'TOA incident solar (SSRD-independent anchor)'),
    ('ssrdc', 'surface_energy_sierra', 'ssrdc', 1e6, True,  'clear-sky surface SW down (no cloud retrieval)'),
    ('strd',  'surface_energy_sierra', 'strd',  1e6, False, 'surface LW down (MELT PATHWAY, previously untested)'),
    ('strdc', 'surface_energy_sierra', 'strdc', 1e6, False, 'clear-sky surface LW down'),
    ('sshf',  'surface_energy_sierra', 'sshf',  1e6, False, 'sensible heat (downward-+; MELT PATHWAY, untested)'),
    ('slhf',  'surface_energy_sierra', 'slhf',  1e6, False, 'latent heat (downward-+)'),
    ('tcc',   'surface_energy_sierra', 'tcc',   1.0, False, 'total cloud cover (fraction, context)'),
]


def window_mean(series, start, end):
    return series.loc[pd.Timestamp(start):pd.Timestamp(end)].mean()


def window_peak(series, start, end):
    # max = most-positive = most energy INTO the surface, for every field here
    # (downward-positive radiative + turbulent fluxes); the melt-relevant extreme.
    return series.loc[pd.Timestamp(start):pd.Timestamp(end)].max()


def load_daily(stem, var, divisor, years):
    files = [DATA_DIR / f'{stem}_{y}.nc' for y in years]
    ds = lib.open_yearly_dataset(files, missing_hint=f'Run the fetch for {stem} first.')
    s = pd.Series(ds[var].values / divisor, index=pd.to_datetime(ds.time.values)).sort_index()
    return s[s.index.month.isin(ANALYSIS_MONTHS)]


def build_catalog(hw_events):
    cat = hw_events.copy()
    cat['month'] = cat.start_date.apply(lambda d: d.month)
    cat = cat[cat.month != 1].reset_index(drop=True)   # drop January
    return cat


def main():
    hw = pd.read_csv(DATA_DIR / 'ca_z500_t700_events_1990-2025_detrended_mindur5.csv',
                     parse_dates=['start_date', 'end_date'])
    hw['start_date'] = hw.start_date.dt.date
    hw['end_date'] = hw.end_date.dt.date
    cats = {
        'z500': build_catalog(hw[(hw.variable == '500 hPa height (ridging)') & (hw.threshold_sd == 1)]),
        't700': build_catalog(hw[(hw.variable == '700 hPa temperature (warm)') & (hw.threshold_sd == 1)]),
    }

    rows = []
    for name, stem, var, divisor, is_solar, note in FIELDS:
        # historical daily series + frozen 1990-2025 climatology + anomaly
        hist = load_daily(stem, var, divisor, YEARS)
        clim = lib.climatology_dict(hist.index, hist.values, window=CLIM_WINDOW, compute_std=False)
        hist_anom = pd.Series(hist.values - lib.lookup_climatology(hist.index, clim), index=hist.index)

        # 2026 daily series + anomaly vs the SAME frozen climatology
        cur = load_daily(stem, var, divisor, [2026])
        cur_anom = pd.Series(cur.values - lib.lookup_climatology(cur.index, clim), index=cur.index)

        for key, cat in cats.items():
            ev = EVENT_2026[key]
            # per-episode mean & peak anomaly across the historical catalog
            ep_mean = np.array([window_mean(hist_anom, r.start_date, r.end_date) for r in cat.itertuples()])
            ep_peak = np.array([window_peak(hist_anom, r.start_date, r.end_date) for r in cat.itertuples()])
            ep_meanraw = np.array([window_mean(hist, r.start_date, r.end_date) for r in cat.itertuples()])

            v_mean = window_mean(cur_anom, ev['start_date'], ev['end_date'])
            v_peak = window_peak(cur_anom, ev['start_date'], ev['end_date'])
            v_meanraw = window_mean(cur, ev['start_date'], ev['end_date'])

            pct_mean = percentileofscore(ep_mean, v_mean, kind='weak')
            pct_peak = percentileofscore(ep_peak, v_peak, kind='weak')
            pct_raw = percentileofscore(ep_meanraw, v_meanraw, kind='weak') if is_solar else np.nan

            # duration-residual placement (removes the long-window dilution of a mean anomaly)
            X = sm.add_constant(cat['duration_days'].values.astype(float))
            model = sm.OLS(ep_mean, X).fit()
            resid_std = model.resid.std(ddof=2)
            pred = model.params[0] + model.params[1] * ev['duration_days']
            z_resid = (v_mean - pred) / resid_std if resid_std > 0 else np.nan

            rows.append(dict(
                field=name, ref=key, note=note, n=len(cat),
                mj_mean_2026=round(float(v_meanraw), 4),
                anom_mean_2026=round(float(v_mean), 4),
                anom_peak_2026=round(float(v_peak), 4),
                pct_mean=round(float(pct_mean), 1),
                pct_peak=round(float(pct_peak), 1),
                pct_raw_absolute=round(float(pct_raw), 1) if is_solar else '',
                dur_resid_sigma=round(float(z_resid), 2),
                hist_anom_min=round(float(ep_mean.min()), 3),
                hist_anom_max=round(float(ep_mean.max()), 3),
            ))

    out = pd.DataFrame(rows)
    OUT_CSV.parent.mkdir(exist_ok=True)
    out.to_csv(OUT_CSV, index=False)

    pd.set_option('display.width', 200, 'display.max_columns', 30)
    print('\n=== P3-#11  SSRD-independent radiative / surface-energy cross-check (Sierra box) ===')
    print('percentile = where March 2026 sits among 1990-2025 ridging episodes '
          '(higher = more extreme / more energy into surface)\n')
    show = ['field', 'ref', 'n', 'mj_mean_2026', 'anom_mean_2026', 'pct_mean',
            'pct_peak', 'pct_raw_absolute', 'dur_resid_sigma']
    print(out[show].to_string(index=False))
    print(f'\nwrote {OUT_CSV}')

    print('\n--- reading guide ---')
    print('SOLAR ENVELOPE (tisr, ssrdc): pct_raw_absolute ~ mid-range confirms incoming solar was '
          'SEASONALLY ORDINARY for a March window, independent of the suspect SSRD cloud-SW retrieval.')
    print('MELT PATHWAY (strd, sshf): a HIGH pct_mean/pct_peak would mean the ridge delivered anomalous '
          'downward-LW / sensible melt energy (the untested channel); a mid pct means that channel was '
          'also ordinary. dur_resid_sigma controls for 2026\'s record-length averaging window.')


if __name__ == '__main__':
    main()
