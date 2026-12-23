#!/usr/bin/env python3
"""
Field-significance (Monte-Carlo tercile-reshuffle) test for the Fig. 7 high-vs-low
frac_asc composite. The composite's "~20-27% of the map at p<0.10" is a POINTWISE count;
with spatial autocorrelation and ~88k grid points that fraction is inflated. This asks:
is the significant AREA larger than expected if the high/low labels were random?

Null: randomly draw 16 "high" + 17 "low" from the 48 episodes (preserving the tercile
group sizes), recompute the HIGH-LOW pointwise Welch-t field, count the fraction of area
with p<0.10. Repeat N times -> null distribution of significant-area fraction. The actual
frac_asc split is field-significant if its fraction exceeds the null (field-p = P(null >= actual)).

Reuses the composite's field loading / climatology / per-episode anomaly maps.

Output: research_review/frac_asc_composite_fieldsig.csv (+ printed summary)
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from scipy.stats import ttest_ind
warnings.filterwarnings('ignore')

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / 'scripts'))
from eulerian_source_sst import load_targets_and_windows
from frac_asc_dynamical_composite import load_field, doy_clim, episode_anom

OUT = REPO / 'research_review'
N_PERM = 1000
PCRIT = 0.10


def sig_area_fraction(arr, hi_idx, lo_idx):
    """Fraction of grid points with Welch-t p<PCRIT for HIGH vs LOW."""
    _, pp = ttest_ind(arr[hi_idx], arr[lo_idx], axis=0, equal_var=False)
    return float(np.nanmean(pp < PCRIT))


def main():
    cases, targets, meta, window_for = load_targets_and_windows()
    em = pd.read_csv(OUT / 'kinematic_entry_n48_episode_means.csv', dtype={'case': str})
    q1, q2 = em.frac_asc.quantile([1 / 3, 2 / 3])
    high = set(em[em.frac_asc >= q2].case); low = set(em[em.frac_asc <= q1].case)
    rng = np.random.default_rng(0)

    specs = [('z300', 'up'), ('u300', 'up'), ('pv', 'pv')]
    rows = []
    for var, src in specs:
        print(f'loading {var} ...', flush=True)
        by_year = load_field(var, src)
        clim = doy_clim(by_year)
        anoms = episode_anom(by_year, clim, window_for, cases)
        hist_cases = [c for c in anoms if str(c)[:4].isdigit()]        # 48 historical
        arr = np.stack([anoms[c].values for c in hist_cases])          # (48,lat,lon)
        hi = [i for i, c in enumerate(hist_cases) if c in high]
        lo = [i for i, c in enumerate(hist_cases) if c in low]
        actual = sig_area_fraction(arr, hi, lo)

        n = len(hist_cases); nhi, nlo = len(hi), len(lo)
        # (1) episode-level null (anti-conservative: ignores winter clustering)
        null = np.empty(N_PERM)
        for k in range(N_PERM):
            perm = rng.permutation(n)
            null[k] = sig_area_fraction(arr, perm[:nhi], perm[nhi:nhi + nlo])
        field_p = float((null >= actual).mean())

        # (2) winter-BLOCK null: whole winters stay together (respects 48 eps = 29 winters)
        winters = {}
        for i, c in enumerate(hist_cases):
            winters.setdefault(str(c)[:4], []).append(i)
        wkeys = list(winters.keys())
        nullb = np.empty(N_PERM)
        for k in range(N_PERM):
            order = rng.permutation(len(wkeys))
            hib, lob, acc = [], [], 0
            for w in order:
                idx = winters[wkeys[w]]
                if acc < nhi:
                    hib += idx; acc += len(idx)
                elif len(lob) < nlo:
                    lob += idx
                else:
                    break
            nullb[k] = sig_area_fraction(arr, hib, lob) if hib and lob else np.nan
        field_pb = float((nullb[np.isfinite(nullb)] >= actual).mean())

        rows.append(dict(field=var, actual_sig_frac=round(actual, 4),
                         null_mean=round(null.mean(), 4), field_p_episode=round(field_p, 4),
                         nullblock_mean=round(np.nanmean(nullb), 4),
                         nullblock_p95=round(np.nanpercentile(nullb, 95), 4),
                         field_p_winterblock=round(field_pb, 4), n_hi=nhi, n_lo=nlo))
        print(f'  {var}: actual={actual*100:.1f}%  | episode-null p={field_p:.3f} '
              f'| WINTER-BLOCK null mean={np.nanmean(nullb)*100:.1f}% p95={np.nanpercentile(nullb,95)*100:.1f}% '
              f'FIELD-p={field_pb:.3f}' + ('  * sig' if field_pb < 0.05 else '  (n.s.)'))

    df = pd.DataFrame(rows)
    df.to_csv(OUT / 'frac_asc_composite_fieldsig.csv', index=False)
    print('\n' + df.to_string(index=False))
    print(f'\nsaved -> {OUT / "frac_asc_composite_fieldsig.csv"}')
    print(f'(N_PERM={N_PERM}, pointwise threshold p<{PCRIT}; field-p = P(random split >= actual sig-area))')


if __name__ == '__main__':
    main()
