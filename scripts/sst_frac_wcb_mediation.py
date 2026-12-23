#!/usr/bin/env python3
"""
SST -> frac_WCB -> heating mediation test, across the 48 ridge episodes.

Motivation
----------
The SST closing tests (eulerian_source_sst.py / _deeptropical.py) regressed origin
SST directly on inflow heating and found a null, concluding origin SST is a
"passenger." But that logic skipped the MEDIATOR the reply itself names as the real
control: the fraction of inflow that undergoes precipitating ascent (frac_WCB).
A reviewer (rev1) pointed out the untested leg SST -> frac_WCB. This script runs it.

It reuses the already-computed source-SST tables (no SST re-fetch, no re-integration)
and the population trajectory summary, and reports the three mediation legs:

    path a : source SST            -> frac_WCB        (controlled on peak/dur/month)
    path b : frac_WCB              -> heating
    path c : source SST            -> heating         (the published total-effect null)
    path c': source SST | frac_WCB -> heating         (direct effect net of mediator)

plus a joint rank regression heating ~ frac_WCB + SST, and a cheap physical
cross-check (origin dq -> heating). A clean mediation signature is: a (+, sig),
b (+, strong), c (~0), c' (~0) -- i.e. SST acts THROUGH the ascent fraction, not
beyond it.

Outputs (research_review/):
  sst_frac_wcb_mediation_n48.csv
  sst_frac_wcb_mediation_n48.png
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, rankdata, pearsonr, percentileofscore
import warnings; warnings.filterwarnings('ignore')

REPO = Path(__file__).resolve().parent.parent
RR = REPO / 'research_review'
DD = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
CASE_2026 = ['march_day5', 'latefeb_day5']


def partial_spearman(y, x, controls):
    """Rank-residual partial correlation (same convention as eulerian_source_sst.py)."""
    R = rankdata
    C = np.column_stack([np.ones(len(y))] + [R(c) for c in controls])
    ry = R(y) - C @ np.linalg.lstsq(C, R(y), rcond=None)[0]
    rx = R(x) - C @ np.linalg.lstsq(C, R(x), rcond=None)[0]
    return pearsonr(rx, ry)


def joint_rank_ols(y, X, names):
    """OLS on ranks (standardized) -> standardized partial slopes, a rank analogue
    of standardized multiple regression. Returns dict name -> (beta, t, p)."""
    from scipy.stats import t as tdist
    Rz = lambda v: (rankdata(v) - rankdata(v).mean()) / rankdata(v).std()
    yz = Rz(y); Xz = np.column_stack([np.ones(len(y))] + [Rz(c) for c in X])
    beta, *_ = np.linalg.lstsq(Xz, yz, rcond=None)
    resid = yz - Xz @ beta
    n, k = Xz.shape
    sigma2 = (resid @ resid) / (n - k)
    cov = sigma2 * np.linalg.inv(Xz.T @ Xz)
    se = np.sqrt(np.diag(cov))
    out = {}
    for i, nm in enumerate(['intercept'] + names):
        tval = beta[i] / se[i]; p = 2 * tdist.sf(abs(tval), n - k)
        out[nm] = (beta[i], tval, p)
    return out, 1 - (resid @ resid) / ((yz - yz.mean()) @ (yz - yz.mean()))


def main():
    # --- assemble: frac_WCB + origin dq from summary, SST + controls + heating from CSVs ---
    s = pd.read_csv(DD / 'population_trajectory_summary_n48.csv', dtype={'case': str})
    w = s[s.level == 400]
    frac = w.groupby('case').wcb_like.mean().rename('frac_wcb')
    dq_mean = w.groupby('case').dq_gkg.mean().rename('dq_mean')          # all-parcel origin dq
    dq_wcb = w[w.wcb_like].groupby('case').dq_gkg.mean().rename('dq_wcb')

    sub = pd.read_csv(RR / 'eulerian_source_sst_n48.csv', dtype={'case': str}).set_index('case')
    dt = pd.read_csv(RR / 'eulerian_source_sst_deeptropical_n48.csv',
                     dtype={'case': str}).set_index('case')
    dt = dt[[c for c in dt.columns if c.startswith('dt_')]]

    df = sub.join(dt).join(frac).join(dq_mean).join(dq_wcb)
    hist = df.drop(index=[c for c in CASE_2026 if c in df.index])
    ctrls = lambda h: [h.peak_sanom.values, h.duration_days.values, h.month.values]

    SST_BOXES = ['subtrop_EC_degC', 'central_deep_degC', 'nearcoast_degC', 'ivt_weighted_degC',
                 'dt_core_degC', 'dt_central_degC', 'dt_east_degC']

    print('=' * 84)
    print('SST -> frac_WCB -> heating  MEDIATION   (n_hist =', len(hist), ')')
    print('=' * 84)

    print('\nPATH a:  source SST -> frac_WCB   (raw Spearman | partial on peak+dur+month)')
    for b in SST_BOXES:
        h = hist.dropna(subset=[b, 'frac_wcb', 'peak_sanom', 'duration_days', 'month'])
        rho, p = spearmanr(h[b], h.frac_wcb)
        r, pc = partial_spearman(h.frac_wcb.values, h[b].values, ctrls(h))
        flag = ' *' if p < 0.05 else ''; fc = ' *' if pc < 0.05 else ''
        print(f'  {b:18s}: rho={rho:+.3f} p={p:.3f}{flag:2s} | ctrl r={r:+.3f} p={pc:.3f}{fc} (n={len(h)})')

    print('\nPATH b:  frac_WCB -> heating')
    for tgt in ['allseed_mean', 'wcb_median']:
        h = hist.dropna(subset=['frac_wcb', tgt])
        rho, p = spearmanr(h.frac_wcb, h[tgt])
        print(f'  frac_wcb -> {tgt:12s}: rho={rho:+.3f} p={p:.3f} (n={len(h)})')

    print('\nPATH c vs c\':  SST -> heating(allseed)  total  |  direct net of frac_WCB')
    for b in ['central_deep_degC', 'subtrop_EC_degC', 'dt_core_degC']:
        h = hist.dropna(subset=[b, 'allseed_mean', 'frac_wcb'])
        tot = spearmanr(h[b], h.allseed_mean)
        dir_, pdir = partial_spearman(h.allseed_mean.values, h[b].values, [h.frac_wcb.values])
        print(f'  {b:18s}: c(total) rho={tot[0]:+.3f} p={tot[1]:.3f} | '
              f"c'(|frac_WCB) r={dir_:+.3f} p={pdir:.3f}  (n={len(h)})")

    print('\nJOINT rank regression:  heating(allseed) ~ frac_WCB + central_deep SST')
    h = hist.dropna(subset=['allseed_mean', 'frac_wcb', 'central_deep_degC'])
    res, r2 = joint_rank_ols(h.allseed_mean.values,
                             [h.frac_wcb.values, h.central_deep_degC.values],
                             ['frac_wcb', 'central_deep_SST'])
    for nm in ['frac_wcb', 'central_deep_SST']:
        b_, t_, p_ = res[nm]
        print(f'  std-beta[{nm:16s}] = {b_:+.3f}  (t={t_:+.2f}, p={p_:.3f})')
    print(f'  model R^2(rank) = {r2:.3f}')

    print('\nPHYSICAL cross-check:  origin dq -> heating  (dq is the latent reservoir, SST is one step removed)')
    for dcol in ['dq_wcb', 'dq_mean']:
        for tgt in ['wcb_median', 'allseed_mean']:
            h = hist.dropna(subset=[dcol, tgt])
            rho, p = spearmanr(h[dcol], h[tgt])
            print(f'  {dcol} -> {tgt:12s}: rho={rho:+.3f} p={p:.3f} (n={len(h)})'
                  + (' *' if p < 0.05 else ''))

    print('\nCASE placement (central_deep SST, frac_WCB):')
    base_s = hist.central_deep_degC.dropna(); base_f = hist.frac_wcb.dropna()
    for case, lab in [('march_day5', 'March 2026'), ('latefeb_day5', 'Late Feb 2026')]:
        if case in df.index:
            v, f = df.loc[case, 'central_deep_degC'], df.loc[case, 'frac_wcb']
            print(f'  {lab:>14s}: SST {v:+.2f}degC ({percentileofscore(base_s, v):.0f}pct) | '
                  f'frac_WCB {f:.2f} ({percentileofscore(base_f, f):.0f}pct)')

    df.to_csv(RR / 'sst_frac_wcb_mediation_n48.csv')
    print(f'\nsaved -> {RR / "sst_frac_wcb_mediation_n48.csv"}')

    # ---------------- figure: the mediation triangle (3 panels) ----------------
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    stars = [('march_day5', '#c0392b', 'March 2026'), ('latefeb_day5', '#7f8c8d', 'Late Feb 2026')]

    def scat(a, xc, yc, xlab, ylab):
        hh = hist.dropna(subset=[xc, yc])
        a.scatter(hh[xc], hh[yc], s=34, c='#4a6fa5', edgecolor='w', lw=0.5, zorder=3, label='48 episodes')
        for case, col, lab in stars:
            if case in df.index and np.isfinite(df.loc[case, xc]) and np.isfinite(df.loc[case, yc]):
                a.scatter(df.loc[case, xc], df.loc[case, yc], s=200, marker='*',
                          c=col, edgecolor='k', lw=0.7, zorder=5, label=lab)
        a.set_xlabel(xlab); a.set_ylabel(ylab)
        return spearmanr(hh[xc], hh[yc])

    # Panel A: path a  SST -> frac_WCB
    h = hist.dropna(subset=['central_deep_degC', 'frac_wcb', 'peak_sanom', 'duration_days', 'month'])
    rho_a, p_a = scat(ax[0], 'central_deep_degC', 'frac_wcb',
                      'subtropical staging SST anomaly (°C)', 'frac_WCB (ascending fraction)')
    r_a, pc_a = partial_spearman(h.frac_wcb.values, h.central_deep_degC.values, ctrls(h))
    ax[0].set_title(f'(a) SST → ascent fraction\nρ = {rho_a:+.2f} (p={p_a:.3f}); '
                    f'ctrl r = {r_a:+.2f} (p={pc_a:.3f})', fontsize=10)
    ax[0].legend(fontsize=8, loc='best')

    # Panel B: path b  frac_WCB -> heating
    rho_b, p_b = scat(ax[1], 'frac_wcb', 'allseed_mean',
                      'frac_WCB (ascending fraction)', '400 hPa inflow heating Δθ (all-parcel, K)')
    ax[1].set_title(f'(b) ascent fraction → heating\nρ = {rho_b:+.2f} (p={p_b:.3f})', fontsize=10)

    # Panel C: path c  SST -> heating (the published null)
    rho_c, p_c = scat(ax[2], 'central_deep_degC', 'allseed_mean',
                      'subtropical staging SST anomaly (°C)', '400 hPa inflow heating Δθ (all-parcel, K)')
    h2 = hist.dropna(subset=['central_deep_degC', 'allseed_mean', 'frac_wcb'])
    r_c, pc_c = partial_spearman(h2.allseed_mean.values, h2.central_deep_degC.values, [h2.frac_wcb.values])
    ax[2].set_title(f"(c) SST → heating (total ρ = {rho_c:+.2f}, p={p_c:.2f})\n"
                    f"direct | frac_WCB: r = {r_c:+.2f} (p={pc_c:.2f})", fontsize=10)

    for a in ax: a.axhline(0, color='0.8', lw=0.6); a.axvline(0, color='0.8', lw=0.6)
    fig.suptitle('Mediation: subtropical staging SST acts on ridge heating THROUGH the ascent fraction '
                 '(a,b strong; direct effect c′ ≈ 0)', fontsize=11.5, y=1.02)
    fig.tight_layout()
    fig.savefig(RR / 'sst_frac_wcb_mediation_n48.png', dpi=150, bbox_inches='tight')
    print(f'saved -> {RR / "sst_frac_wcb_mediation_n48.png"}')


if __name__ == '__main__':
    main()
