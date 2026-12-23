#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# H1 open item: water-year-CLUSTERED inference on the energy-balance closure test's
# monthly residual structure.
#
# The closure test's headline is a Kruskal-Wallis across the Feb/Mar/Apr temperature-
# model residuals, p=0.0001 (the temperature index over-predicts Feb, under-predicts
# April). That KW treats the 33 ridging episodes as 33 independent samples, but they
# cluster by water year (CLAUDE.md Sec 6.4: account for temporal dependence). The
# three-way test is year-clustered (year-blocked bootstrap); this one is the single
# headline test that is NOT -- flagged in the report, never re-run. With 33 episodes
# spread over only 24 water years (8 years contribute >1, up to 3), the effective n
# is < 33, so the exact p is optimistic. This script quantifies by how much.
#
# Two cluster-robust tests, reported against the naive KW:
#   (1) cluster-robust OLS  resid ~ C(month)  with SEs clustered by water year
#       -> clustered p on the April (and March) mean-residual shift;
#   (2) year-BLOCK bootstrap (resample the 24 water years with replacement) of the
#       April-minus-Feb median residual -> 90% CI + two-sided p.
#
# Reuses enhanced_temperature_index.build_d (same closure-test episode set + obs melt).
#
# Usage:  python closure_residual_year_clustered.py
# Output: research_review/closure_residual_year_clustered.csv  +  printed verdict.

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import kruskal

sys.path.insert(0, str(Path.cwd() / 'scripts'))
from enhanced_temperature_index import build_d

OUT_CSV = Path('research_review/closure_residual_year_clustered.csv')
N_BOOT = 100_000
RNG = np.random.default_rng(20261222)


def main():
    d = build_d()
    d['wy'] = pd.to_datetime(d['start_date']).dt.year
    # Model-T residual: the closure test's temperature-only OLS (obs_dswe ~ pdd, w/ intercept)
    m_t = sm.OLS(d['obs_dswe_mm'], sm.add_constant(d[['pdd']])).fit()
    d['resid'] = m_t.resid
    n, n_wy = len(d), d.wy.nunique()

    print('=== H1: water-year-clustered inference on the closure monthly residuals ===')
    print(f'    n={n} episodes over {n_wy} water years (effective n < {n}); Model-T R2={m_t.rsquared:.3f}\n')
    print('residual median by month (mm):')
    print(d.groupby('month')['resid'].agg(['median', 'mean', 'count']).round(1).to_string())

    # ---- (0) naive KW (the published headline) ----
    H, p_kw = kruskal(*[d.loc[d.month == m, 'resid'].values for m in (2, 3, 4)])
    print(f'\n(0) NAIVE Kruskal-Wallis (episodes treated iid): H={H:.2f}, p={p_kw:.5f}  (published headline)')

    # ---- (1) cluster-robust OLS, SEs clustered by water year ----
    m_naive = smf.ols('resid ~ C(month)', data=d).fit()
    m_clu = smf.ols('resid ~ C(month)', data=d).fit(cov_type='cluster', cov_kwds={'groups': d['wy']})
    apr_key = [k for k in m_clu.params.index if '4' in k][0]
    mar_key = [k for k in m_clu.params.index if '3' in k][0]
    print('\n(1) cluster-robust OLS  resid ~ C(month)  (Feb = reference):')
    print(f'    April shift = {m_clu.params[apr_key]:+.1f} mm: naive OLS p={m_naive.pvalues[apr_key]:.4f} '
          f'-> water-year-clustered p={m_clu.pvalues[apr_key]:.4f}')
    print(f'    March shift = {m_clu.params[mar_key]:+.1f} mm: naive OLS p={m_naive.pvalues[mar_key]:.4f} '
          f'-> water-year-clustered p={m_clu.pvalues[mar_key]:.4f}')
    # single-contrast April-vs-rest, clustered
    d['is_apr'] = (d.month == 4).astype(int)
    m_apr = smf.ols('resid ~ is_apr', data=d).fit(cov_type='cluster', cov_kwds={'groups': d['wy']})
    print(f'    April-vs-rest contrast: {m_apr.params["is_apr"]:+.1f} mm, clustered p={m_apr.pvalues["is_apr"]:.4f}')

    # ---- (2) year-block bootstrap of the April-minus-Feb median residual ----
    wys = d.wy.unique()
    groups = {w: d[d.wy == w] for w in wys}
    obs_diff = d.loc[d.month == 4, 'resid'].median() - d.loc[d.month == 2, 'resid'].median()
    diffs = []
    for _ in range(N_BOOT):
        pick = RNG.choice(wys, size=len(wys), replace=True)
        bs = pd.concat([groups[w] for w in pick], ignore_index=True)
        a = bs.loc[bs.month == 4, 'resid']
        f = bs.loc[bs.month == 2, 'resid']
        if len(a) and len(f):
            diffs.append(a.median() - f.median())
    diffs = np.array(diffs)
    lo, hi = np.percentile(diffs, [5, 95])
    p_boot = 2 * min((diffs <= 0).mean(), (diffs >= 0).mean())
    print(f'\n(2) year-BLOCK bootstrap ({N_BOOT:,} resamples of the {n_wy} water years):')
    print(f'    April-minus-Feb median residual = {obs_diff:+.1f} mm, 90% CI [{lo:+.1f}, {hi:+.1f}], '
          f'two-sided p={p_boot:.4f}')

    # ---- verdict ----
    survives = (m_clu.pvalues[apr_key] < 0.05) and (lo > 0)
    print('\n--- VERDICT ---')
    if survives:
        print(f'  The April residual SURVIVES water-year clustering: clustered p={m_clu.pvalues[apr_key]:.4f} '
              f'(<0.05) and')
        print(f'  the year-block-bootstrap 90% CI on the April-Feb gap excludes 0 ([{lo:+.0f},{hi:+.0f}] mm).')
        print(f'  Clustering is mild here ({n_wy} years for {n} episodes, only 8 years with >1), so the exact')
        print(f'  KW p=0.0001 is optimistic but the sign pattern and significance hold -- the "p optimistic"')
        print(f'  caveat does NOT overturn the headline. Report the clustered p ({m_clu.pvalues[apr_key]:.3f}) as the')
        print(f'  honest figure, not 0.0001.')
    else:
        print(f'  The April residual does NOT clearly survive clustering (clustered p={m_clu.pvalues[apr_key]:.4f}, '
              f'CI [{lo:+.0f},{hi:+.0f}]); the KW p=0.0001 materially overstates the evidence.')

    pd.DataFrame([dict(test='naive_KW', stat=round(H, 2), p=round(p_kw, 5)),
                  dict(test='clustered_OLS_April', stat=round(m_clu.params[apr_key], 1), p=round(m_clu.pvalues[apr_key], 4)),
                  dict(test='clustered_OLS_March', stat=round(m_clu.params[mar_key], 1), p=round(m_clu.pvalues[mar_key], 4)),
                  dict(test='yearblock_boot_AprMinusFeb', stat=round(obs_diff, 1), p=round(p_boot, 4))]
                 ).to_csv(OUT_CSV, index=False)
    print(f'\nwrote {OUT_CSV}')


if __name__ == '__main__':
    main()
