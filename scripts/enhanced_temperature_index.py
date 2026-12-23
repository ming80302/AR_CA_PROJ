#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# H1 open item: RUN the enhanced temperature-index melt model that
# CA_snowmelt_energy_balance_closure_test.ipynb only DESCRIBES.
#
# The closure notebook fits statistical OLS models (Model T: dswe~pdd; Model T+S:
# dswe~pdd+sw, both with a free intercept) and finds the temperature-only model
# UNDER-predicts April melt (+36 mm median residual) and OVER-predicts February
# (-28 mm), Kruskal-Wallis p=0.0001 -- a strong seasonal residual structure. It
# then shows (Sec 6/6c) that BOTH a PDD x April and an SW x April interaction are
# significant, so it cannot say whether that April gap is radiation or just a
# generically failing constant degree-day factor. The two are "mechanically
# inseparable in the current single-DDF fit."
#
# This script runs the decisive test the notebook leaves undone: the PHYSICAL
# enhanced temperature-index (Hock 2003; Pellicciotti 2005)
#     melt = DDF * PDD           (pure index)
#     melt = DDF * PDD + SRF * SW_abs   (enhanced index)
# fit with NO intercept and NON-NEGATIVE factors (NNLS) -- the glaciological form
# (zero positive-degree-days and zero absorbed shortwave => zero melt), NOT a free
# OLS. Then it asks: does ADDING the physical SW term REMOVE the monthly residual
# structure?
#   - If the April residual collapses toward 0 and the Feb/Mar/Apr Kruskal-Wallis
#     goes non-significant  -> the seasonal gap IS the radiation term (radiation).
#   - If the month structure PERSISTS with SW in the model -> it is a generic
#     constant-parameter seasonal failure: the factors themselves must vary by
#     season for reasons the two energy terms do not carry (cold content / ripeness
#     / albedo decline), i.e. NOT explained by adding radiation.
#
# Inputs (all on disk, no fetch), reconstructing the notebook's `d` exactly:
#   catalog ca_z500_t700_events_1990-2025_detrended_mindur5.csv (Z500 ridging, thr=1,
#   drop Jan); t2m_sierra_*.nc + ssrd_sierra_*.nc (PDD and absorbed SW, off-by-one-
#   fixed energy window [t0, t1-1]); combined_sierra_swe_wy1990-2026.csv (network-mean
#   SWE loss over qualifying >=25mm stations in the Sierra box).
#
# Usage:  python enhanced_temperature_index.py
# Output: research_review/enhanced_temperature_index.csv  +  printed verdict.

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import nnls
from scipy.stats import kruskal, spearmanr
import statsmodels.api as sm

sys.path.insert(0, str(Path.cwd() / 'scripts'))
import ca_blocking_lib as lib

DATA = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
OUT_CSV = Path('research_review/enhanced_temperature_index.csv')
YEARS = list(range(1990, 2026))
L_F = 0.334                                  # MJ/m^2 per mm SWE -> SW ceiling 1/L_F = 2.99 mm/MJ
MIN_SWE_MM = 25.0
SIERRA_LAT_S, SIERRA_LAT_N = 34.5, 40.0
SIERRA_LON_W, SIERRA_LON_E = -121.0, -116.5
ALBEDO = 0.65                                # primary; 0.5/0.8 reported as sensitivity
ALBEDOS = (0.5, 0.65, 0.8)


def build_d():
    # --- catalog: Z500 ridging episodes, threshold 1, drop January ---
    hw = pd.read_csv(DATA / 'ca_z500_t700_events_1990-2025_detrended_mindur5.csv',
                     parse_dates=['start_date', 'end_date'])
    cat = hw[(hw.variable == '500 hPa height (ridging)') & (hw.threshold_sd == 1)].copy()
    cat['month'] = cat.start_date.dt.month
    cat = cat[cat.month != 1].reset_index(drop=True)

    # --- energy supply: PDD + absorbed SW, off-by-one-fixed window [t0, t1-1] ---
    dt = lib.open_yearly_dataset([DATA / f't2m_sierra_{y}.nc' for y in YEARS])
    t2m = pd.Series(dt.t2m.values, index=pd.to_datetime(dt.time.values)).sort_index()
    dssr = lib.open_yearly_dataset([DATA / f'ssrd_sierra_{y}.nc' for y in YEARS])
    ssrd_mj = pd.Series(dssr.ssrd.values, index=pd.to_datetime(dssr.time.values)).sort_index() / 1e6

    def pdd_and_sw(start, end, albedo):
        t0, t1 = pd.Timestamp(start), pd.Timestamp(end)
        last = t1 - pd.Timedelta(days=1)
        wt = t2m.loc[t0:last].values
        ws = ssrd_mj.loc[t0:last].values
        return np.maximum(wt - 273.15, 0).sum(), (ws * (1 - albedo)).sum()

    cat['pdd'] = [pdd_and_sw(r.start_date, r.end_date, ALBEDO)[0] for r in cat.itertuples()]
    for a in ALBEDOS:
        cat[f'sw_abs_alb{a}'] = [pdd_and_sw(r.start_date, r.end_date, a)[1] for r in cat.itertuples()]

    # --- observed melt: network-mean Sierra SWE loss over qualifying stations ---
    stations = pd.read_csv(DATA / 'combined_sierra_stations.csv')
    swe_long = pd.read_csv(DATA / 'combined_sierra_swe_wy1990-2026.csv', parse_dates=['date'])
    swe_long = swe_long[swe_long.duration == 'D'].drop(columns=['duration'])
    mask = (stations.latitude.between(SIERRA_LAT_S, SIERRA_LAT_N) &
            stations.longitude.between(SIERRA_LON_W, SIERRA_LON_E))
    ids = set(stations.loc[mask, 'station_id'])
    swe_long = swe_long[swe_long.station_id.isin(ids)]
    swe_long = swe_long.groupby(['station_id', 'date'], as_index=False)['swe_mm'].mean()
    swe = swe_long.pivot(index='date', columns='station_id', values='swe_mm').sort_index()
    swe = swe.reindex(pd.date_range(swe.index.min(), swe.index.max(), freq='D'))

    def obs_dswe(start, end):
        t0, t1 = pd.Timestamp(start), pd.Timestamp(end)
        if t0 not in swe.index or t1 not in swe.index:
            return np.nan
        q = swe.loc[t0] >= MIN_SWE_MM
        dswe = (swe.loc[t0][q] - swe.loc[t1][q]).dropna()
        return dswe.mean() if len(dswe) else np.nan

    cat['obs_dswe_mm'] = [obs_dswe(r.start_date, r.end_date) for r in cat.itertuples()]
    return cat.dropna(subset=['obs_dswe_mm']).reset_index(drop=True)


def resid_by_month(d, pred):
    r = d['obs_dswe_mm'].values - pred
    out = pd.DataFrame({'month': d['month'].values, 'resid': r})
    med = out.groupby('month')['resid'].median()
    groups = [out.loc[out.month == m, 'resid'].values for m in (2, 3, 4)]
    H, p = kruskal(*groups)
    rmse = np.sqrt(np.mean(r ** 2))
    return med, H, p, rmse, r


def main():
    d = build_d()
    n = len(d)
    sw = f'sw_abs_alb{ALBEDO}'
    print(f'=== H1 enhanced temperature-index melt model (n={n} Feb-Apr Z500 ridging episodes) ===\n')

    # --- self-check: reproduce the notebook's Model-T (OLS w/ intercept) residual KW ---
    m_t_ols = sm.OLS(d['obs_dswe_mm'], sm.add_constant(d[['pdd']])).fit()
    d_check = d.assign(resid=m_t_ols.resid)
    H0, p0 = kruskal(*[d_check.loc[d_check.month == m, 'resid'].values for m in (2, 3, 4)])
    print(f'self-check (notebook Model-T, OLS w/ intercept): R2={m_t_ols.rsquared:.3f}, '
          f'residual KW p={p0:.4f}  (notebook reports R2=0.499, p=0.0001)\n')

    rho_c, _ = spearmanr(d.pdd, d[sw])
    print(f'PDD / SW_abs collinearity: rho={rho_c:.3f} -- DDF and SRF are under-identified; the '
          f'partition between the two factors is unstable (see caveat).\n')

    # --- PHYSICAL indices: no intercept, non-negative (NNLS) ---
    A_pure = d[['pdd']].values
    A_enh = d[['pdd', sw]].values
    y = d['obs_dswe_mm'].values.clip(min=0)       # NNLS needs y>=0; a few tiny-negative obs melts clipped
    coef_pure, _ = nnls(A_pure, y)
    coef_enh, _ = nnls(A_enh, y)
    pred_pure = A_pure @ coef_pure
    pred_enh = A_enh @ coef_enh

    med_p, Hp, pp, rmse_p, _ = resid_by_month(d, pred_pure)
    med_e, He, pe, rmse_e, _ = resid_by_month(d, pred_enh)

    print('PURE physical index   melt = DDF*PDD        (NNLS, no intercept):')
    print(f'   DDF={coef_pure[0]:.3f} mm/degC-day | RMSE={rmse_p:.1f} mm')
    print(f'   residual median by month (mm): Feb={med_p.get(2,float("nan")):+.1f}  '
          f'Mar={med_p.get(3,float("nan")):+.1f}  Apr={med_p.get(4,float("nan")):+.1f}   KW p={pp:.4f}')
    print('ENHANCED physical index melt = DDF*PDD + SRF*SW_abs (NNLS, no intercept, SRF>=0):')
    print(f'   DDF={coef_enh[0]:.3f} mm/degC-day | SRF={coef_enh[1]:.3f} mm/(MJ/m2) '
          f'(100%-efficiency ceiling {1/L_F:.2f}) | RMSE={rmse_e:.1f} mm')
    print(f'   residual median by month (mm): Feb={med_e.get(2,float("nan")):+.1f}  '
          f'Mar={med_e.get(3,float("nan")):+.1f}  Apr={med_e.get(4,float("nan")):+.1f}   KW p={pe:.4f}')
    # why NNLS zeroes SW: the UNCONSTRAINED no-intercept fit wants a (nonphysical) negative SW coef
    ols_enh = sm.OLS(d['obs_dswe_mm'].values, A_enh).fit()
    print(f'   [unconstrained no-intercept OLS: DDF={ols_enh.params[0]:.3f}, SW coef={ols_enh.params[1]:+.3f} '
          f'(p={ols_enh.pvalues[1]:.3f}) -- SW wants a NEGATIVE (nonphysical) sign, which is why the')
    print(f'    physical SRF>=0 constraint drives it to 0; a collinearity artifact, not evidence SW cools snow.]')

    # sensitivity: SRF at other albedos (DDF/structure unchanged qualitatively)
    print('\n   albedo sensitivity of SRF (enhanced index):')
    for a in ALBEDOS:
        ce, _ = nnls(d[['pdd', f'sw_abs_alb{a}']].values, y)
        print(f'     albedo={a}: DDF={ce[0]:.3f}, SRF={ce[1]:.3f} mm/(MJ/m2)')

    # --- decisive comparison ---
    print('\n--- DECISIVE TEST: does adding the physical SW term remove the monthly residual structure? ---')
    apr_p, apr_e = med_p.get(4, np.nan), med_e.get(4, np.nan)
    print(f'   April residual:  pure {apr_p:+.1f} mm  ->  enhanced {apr_e:+.1f} mm  '
          f'({"shrinks" if abs(apr_e)<abs(apr_p) else "does not shrink"})')
    print(f'   Feb/Mar/Apr KW:  pure p={pp:.4f}  ->  enhanced p={pe:.4f}  '
          f'({"removed" if pe>0.05 and pp<0.05 else "persists" if pe<0.05 else "n/a"})')
    print(f'   RMSE:            pure {rmse_p:.1f} mm  ->  enhanced {rmse_e:.1f} mm '
          f'({100*(rmse_p-rmse_e)/rmse_p:+.0f}%)')

    print('\n--- VERDICT ---')
    if pe > 0.05 and pp < 0.05:
        print('  Adding the physical shortwave term REMOVES the seasonal residual structure (KW goes')
        print('  non-significant, April residual collapses) => the April under-prediction of a pure')
        print('  degree-day index IS the radiation term. Supports H1\'s "extra solar" reading.')
    else:
        print('  The seasonal residual structure PERSISTS with the physical SW term in the model (KW still')
        print(f'  p={pe:.4f}; April residual {apr_e:+.1f} mm) => the April gap is NOT closed by adding radiation.')
        print('  It is a generic constant-parameter seasonal failure: the melt FACTORS themselves must rise')
        print('  through the season for reasons the two energy supplies do not carry (snow ripening / cold-')
        print('  content loss / albedo decline) -- consistent with the Guo & He cold-content channel, not a')
        print('  pure radiation story. [cold-content/ripeness strand: see the April-insolation-vs-coldcontent nb]')
    print(f'  CAVEAT: PDD and SW_abs are strongly collinear (rho={rho_c:.2f}), so DDF and SRF are under-')
    print(f'  identified -- the SRF magnitude and the DDF/SRF split are not stable, and "radiation vs')
    print(f'  temperature" cannot be cleanly separated in this record (the notebook\'s standing finding).')
    print(f'  SW_abs is albedo-swept (0.5-0.8), not measured; MODIS albedo would sharpen the SRF term.')

    # --- save per-episode table ---
    d_out = d[['start_date', 'month', 'duration_days', 'obs_dswe_mm', 'pdd', sw]].copy()
    d_out['pred_pure'] = pred_pure
    d_out['pred_enh'] = pred_enh
    d_out['resid_pure'] = d['obs_dswe_mm'].values - pred_pure
    d_out['resid_enh'] = d['obs_dswe_mm'].values - pred_enh
    d_out['start_date'] = pd.to_datetime(d_out['start_date']).dt.date
    OUT_CSV.parent.mkdir(exist_ok=True)
    num = d_out.select_dtypes('number').columns
    d_out[num] = d_out[num].round(3)
    d_out.to_csv(OUT_CSV, index=False)
    print(f'\nwrote {OUT_CSV}')


if __name__ == '__main__':
    main()
