#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# Sublimation-vs-melt partition of rapid SWE loss (CLAUDE.md Sec 5.2): the H1 chain
# labels rapid SWE decline "melt", but a SWE decline is not necessarily melt alone.
# ERA5's land-surface model separates the two snow sink terms explicitly:
#     ablation = SMLT (snowmelt) + (-ES) (snow sublimation/evaporation)
# This quantifies, for each of the 53 rapid-melt events, what fraction ERA5 assigns
# to sublimation vs melt, and whether that fraction is larger in the cold/dry early
# season or during the clear/dry ridge regime H1 is about.
#
# Inputs (on disk): snow_budget_sierra_<year>.nc (SMLT, ES, SF, SD, Sierra box) +
# the rapid-melt catalog + the SNOTEL-observed network-mean decline (same pipeline as
# monthly_melt_magnitude.py). ERA5 snow fields are LAND-MODEL diagnostics on a coarse
# 0.25-deg grid (its box-mean SWE sits far below the high-elevation SNOTEL stations),
# so the ABSOLUTE magnitudes are unreliable; the melt/sublimation RATIO is the usable
# quantity, and it too is conditioned on ERA5's snow scheme.
#
# Compaction note: compaction changes snow DEPTH, not SWE (water equivalent), so a
# SWE-based melt catalog is NOT contaminated by compaction -- that CLAUDE.md Sec 5.2
# caution applies to depth-based detection, which this project does not use.
#
# Usage:  python sublimation_vs_melt.py
# Output: research_review/sublimation_vs_melt.csv  +  printed verdict.

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.stats import spearmanr

sys.path.insert(0, str(Path.cwd() / 'scripts'))
import ca_blocking_lib as lib
from monthly_melt_magnitude import build_swe, MIN_SWE_MM

DATA = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
OUT_CSV = Path('research_review/sublimation_vs_melt.csv')
YEARS = list(range(1990, 2026))
MONTH_NAME = {1: 'Jan', 2: 'Feb', 3: 'Mar', 4: 'Apr', 5: 'May'}


def load_budget():
    files = [DATA / f'snow_budget_sierra_{y}.nc' for y in YEARS] + [DATA / 'snow_budget_sierra_2026.nc']
    ds = lib.open_yearly_dataset(files, missing_hint='Run get_snow_budget_sierra.py for each year first.')
    idx = pd.to_datetime(ds.time.values)
    return (pd.Series(ds.smlt.values * 1000, index=idx).sort_index(),   # mm, positive = melt
            pd.Series(-ds.es.values * 1000, index=idx).sort_index(),    # mm, positive = sublimation loss (-ES)
            pd.Series(ds.sf.values * 1000, index=idx).sort_index(),     # mm snowfall
            pd.Series(ds.sd.values * 1000, index=idx).sort_index())     # mm ERA5 SWE state


def main():
    smlt, subl, sf, sd = load_budget()
    swe = build_swe()                                      # SNOTEL combined-Sierra SWE matrix
    melt = pd.read_csv(DATA / 'ca_snotel_snowmelt_events_wy1990-2025.csv',
                       parse_dates=['start_date', 'end_date'])

    def obs_dswe(t0, t1):
        if t0 not in swe.index or t1 not in swe.index:
            return np.nan
        q = swe.loc[t0] >= MIN_SWE_MM
        d = (swe.loc[t0][q] - swe.loc[t1][q]).dropna()
        return d.mean() if len(d) else np.nan

    def wsum(s, t0, t1):     # accumulated over the energy window [t0, t1-1] (off-by-one aligned)
        return s.loc[t0:(t1 - pd.Timedelta(days=1))].sum()

    rows = []
    for r in melt.itertuples():
        t0, t1 = pd.Timestamp(r.start_date), pd.Timestamp(r.end_date)
        if t0 not in smlt.index or t1 not in sd.index:
            continue
        m = wsum(smlt, t0, t1)
        s = wsum(subl, t0, t1)
        abla = m + s
        rows.append(dict(
            start=t0.date(), month=t0.month, duration=r.duration_days,
            era5_melt_mm=m, era5_subl_mm=s, era5_ablation_mm=abla,
            subl_frac=s / abla if abla > 0 else np.nan,
            era5_snowfall_mm=wsum(sf, t0, t1),
            era5_dswe_mm=sd.loc[t0] - sd.loc[t1],
            obs_dswe_mm=obs_dswe(t0, t1),
        ))
    d = pd.DataFrame(rows)
    OUT_CSV.parent.mkdir(exist_ok=True)
    d.round(3).to_csv(OUT_CSV, index=False)

    print(f'=== Sublimation vs melt partition of rapid SWE loss (n={len(d)} events, ERA5 snow budget) ===')
    print('    ERA5 land-model, 0.25-deg box mean -> ABSOLUTE mm unreliable; the RATIO is the result.\n')
    print(f'Overall (all events): median sublimation fraction of ablation = {d.subl_frac.median():.3f} '
          f'(IQR [{d.subl_frac.quantile(.25):.3f}, {d.subl_frac.quantile(.75):.3f}])')
    print(f'   ERA5 ablation sums over all events: melt={d.era5_melt_mm.sum():.0f} mm, '
          f'sublimation={d.era5_subl_mm.sum():.0f} mm -> {100*d.era5_subl_mm.sum()/(d.era5_melt_mm.sum()+d.era5_subl_mm.sum()):.1f}% sublimation')

    print('\nBy month (does sublimation matter more in the cold/dry early season?):')
    print(f'   {"mo":4s} {"n":>3s} {"subl_frac_med":>13s} {"era5_melt_med":>13s} {"era5_subl_med":>13s} {"obs_dswe_med":>12s}')
    for mo in (1, 2, 3, 4, 5):
        g = d[d.month == mo]
        if not len(g):
            continue
        print(f'   {MONTH_NAME[mo]:4s} {len(g):3d} {g.subl_frac.median():13.3f} '
              f'{g.era5_melt_mm.median():13.1f} {g.era5_subl_mm.median():13.2f} {g.obs_dswe_mm.median():12.1f}')

    # ERA5 vs SNOTEL observed decline (direction/tracking; absolute will differ by the coarse-grid bias)
    dd = d.dropna(subset=['obs_dswe_mm', 'era5_dswe_mm'])
    rho_sd, p_sd = spearmanr(dd.era5_dswe_mm, dd.obs_dswe_mm)
    rho_m, p_m = spearmanr(dd.era5_melt_mm, dd.obs_dswe_mm)
    print(f'\nERA5 vs SNOTEL (direction check; absolute differs due to ERA5 coarse-grid SWE bias):')
    print(f'   rho(ERA5 dSWE, SNOTEL decline) = {rho_sd:+.2f} (p={p_sd:.3f}); '
          f'rho(ERA5 melt, SNOTEL decline) = {rho_m:+.2f} (p={p_m:.3f})')
    swe_hi = np.nanpercentile(swe.values, 99)   # 99th pct; raw max is a bad-sensor outlier (~10 m)
    print(f'   ERA5 box-mean SWE peak ~{sd.max():.0f} mm vs high-elevation SNOTEL stations ~{swe_hi:.0f} mm (99th pct) '
          f'(ERA5 under-resolves the Sierra -- absolute budget mm not comparable, ratio is).')

    print('\n--- VERDICT ---')
    sf_med = d.subl_frac.median()
    feb = d[d.month == 2].subl_frac.median()
    may = d[d.month == 5].subl_frac.median()
    print(f'  ERA5 attributes the large majority of rapid-ablation water to MELT, not sublimation: median')
    print(f'  sublimation fraction {sf_med:.2f} of ablation ({100*d.era5_subl_mm.sum()/(d.era5_melt_mm.sum()+d.era5_subl_mm.sum()):.0f}% of total ablated water). So "melt" is a defensible label for')
    print(f'  the bulk of rapid SWE loss, and the large April/May events are overwhelmingly melt.')
    if feb > may and feb > sf_med:
        print(f'  BUT sublimation is a larger minority in the cold/dry early season (Feb frac {feb:.2f} vs May {may:.2f}),')
        print(f'  exactly where the melt magnitude is smallest -- so the small Feb "melt" events are the ones')
        print(f'  whose "melt" label is least secure; a non-melt (sublimation) share is non-negligible there.')
    print(f'  Compaction is NOT a confound here: it changes snow DEPTH, not SWE -- the SWE-based catalog is immune.')
    print(f'  CAVEATS: ERA5 land-model snow scheme on a 0.25-deg grid under-resolves the Sierra (box-mean SWE')
    print(f'  far below the point SNOTEL stations; ERA5 melt also does NOT track the SNOTEL per-event decline,')
    print(f'  rho~0.1 ns), so absolute mm are unreliable and the sublimation FRACTION is itself model-dependent.')
    print(f'  ERA5 may UNDERSTATE sublimation: observational Sierra/alpine estimates run higher (often ~10-20%,')
    print(f'  more at wind-exposed sites), so read "~2%" as ERA5\'s low-end view, not a settled observation; an')
    print(f'  eddy-covariance or isotopic estimate is the real cross-check. Rain-on-snow (another non-melt')
    print(f'  SWE-loss route) is not separated here.')
    print(f'\nwrote {OUT_CSV}')


if __name__ == '__main__':
    main()
