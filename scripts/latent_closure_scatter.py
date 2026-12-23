#!/usr/bin/env python3
"""
Latent-heat closure scatter: dtheta vs the net-moisture-loss prediction -(L/cp)*dq,
across all 400 hPa inflow parcels of the 48 historical ridge episodes.

Directly answers the reviewer's thermodynamic argument ("if parcels rise from the
boundary layer they must heat"): the per-parcel heating DOES follow a latent-heat
line with the correct sign and near-unit slope -- but with two honest qualifications
this figure makes visible:

  1. It is a monotonic CORRELATE, not a closure: slope ~0.93, r~0.62, a ~-2.3 K
     radiative/mixing intercept, and real scatter.
  2. Net dq UNDER-counts gross condensation for the deepest ascenders: March's
     episode-mean dtheta (18.1 K) sits ~8 K ABOVE its net-dq latent prediction
     (9.7 K; dq=-3.9 g/kg) -- repeated condense-replenish-rainout along the 10-day
     inflow that a net end-to-end dq cannot see. The deep-ascent tail is exactly
     where the report leans hardest, so the figure shows the under-closure rather
     than hiding it.

This reinforces the ascent-control thesis: the extra heating over the net-dq line
is a deep-ascent signature, not a moisture-supply one.

Output: research_review/latent_closure_scatter_n48.{png,csv-not-needed}
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import linregress
import warnings; warnings.filterwarnings('ignore')

REPO = Path(__file__).resolve().parent.parent
RR = REPO / 'research_review'
DD = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
L_CP = 2.5e6 / 1004.0           # ~2490 K per (kg/kg) == 2.49 K per g/kg
CASE_2026 = ['march_day5', 'latefeb_day5']


def main():
    s = pd.read_csv(DD / 'population_trajectory_summary_n48.csv', dtype={'case': str})
    d400 = s[s.level == 400].copy()
    d400['latent_pred'] = -(L_CP / 1000.0) * d400.dq_gkg      # K, from net moisture loss

    hist = d400[~d400.case.isin(CASE_2026)]
    mar = d400[d400.case == 'march_day5']
    lf = d400[d400.case == 'latefeb_day5']

    lr = linregress(hist.latent_pred, hist.dtheta)
    print(f'n hist parcels = {len(hist)}')
    print(f'dtheta ~ -(L/cp)dq : slope={lr.slope:.3f} r={lr.rvalue:.3f} '
          f'intercept={lr.intercept:.2f}K p={lr.pvalue:.1e}')
    for sub, lab in [(mar, 'March'), (lf, 'Late Feb')]:
        dth, pred = sub.dtheta.mean(), sub.latent_pred.mean()
        print(f'{lab}: mean dtheta={dth:.1f}K  latent_pred={pred:.1f}K  '
              f'residual={dth-pred:+.1f}K  ratio={dth/pred:.2f}')

    fig, ax = plt.subplots(figsize=(6.6, 6.0))
    lim = [-20, 40]
    # 1:1 (perfect closure) and the fitted line
    ax.plot(lim, lim, color='0.5', ls='--', lw=1.2, zorder=1,
            label='1:1 (perfect latent closure)')
    xs = np.array(lim)
    ax.plot(xs, lr.intercept + lr.slope * xs, color='#1f6f4a', lw=1.8, zorder=2,
            label=f'fit: slope={lr.slope:.2f}, r={lr.rvalue:.2f}\nintercept={lr.intercept:.1f} K')
    # historical parcel cloud
    ax.scatter(hist.latent_pred, hist.dtheta, s=10, c='#9bb3c9', alpha=0.45,
               edgecolor='none', zorder=3, label=f'1200 historical parcels')
    # March's own parcels (the deep-ascent tail) + its mean
    ax.scatter(mar.latent_pred, mar.dtheta, s=26, c='#c0392b', alpha=0.8,
               edgecolor='w', lw=0.3, zorder=4, label="March 2026 parcels")
    ax.scatter(mar.latent_pred.mean(), mar.dtheta.mean(), s=260, marker='*',
               c='#c0392b', edgecolor='k', lw=0.8, zorder=6, label='March 2026 mean')
    ax.scatter(lf.latent_pred.mean(), lf.dtheta.mean(), s=240, marker='*',
               c='#7f8c8d', edgecolor='k', lw=0.8, zorder=6, label='Late Feb 2026 mean')

    # annotate March's +8 K under-closure as a vertical gap to the 1:1 line
    mp, md = mar.latent_pred.mean(), mar.dtheta.mean()
    ax.annotate('', xy=(mp, md), xytext=(mp, mp),
                arrowprops=dict(arrowstyle='<->', color='#c0392b', lw=1.3))
    ax.text(mp + 1.2, (md + mp) / 2, f'+{md-mp:.0f} K\nabove 1:1\n(net dq under-\ncounts gross\ncondensation)',
            fontsize=8.5, color='#c0392b', va='center')

    ax.axhline(0, color='0.8', lw=0.6); ax.axvline(0, color='0.8', lw=0.6)
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect('equal')
    ax.set_xlabel('net-moisture-loss latent prediction  $-(L/c_p)\\,\\Delta q$  (K)')
    ax.set_ylabel('actual diabatic heating  $\\Delta\\theta$  (K)')
    ax.set_title('Per-parcel heating follows a latent-heat line (slope ~0.93)\n'
                 'but net $\\Delta q$ under-closes in the deep-ascent tail (March ~1.9x)',
                 fontsize=10.5)
    ax.legend(fontsize=7.8, loc='upper left', framealpha=0.9)
    fig.tight_layout()
    out = RR / 'latent_closure_scatter_n48.png'
    fig.savefig(out, dpi=150, bbox_inches='tight')
    print(f'saved -> {out}')


if __name__ == '__main__':
    main()
