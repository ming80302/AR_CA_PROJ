#!/usr/bin/env python
"""
H2 item 2 -- independent-reanalysis cross-check of the March-2026 400-hPa diabatic-
warming RANKING (the project's central discriminator: episode-mean dtheta 18.1 K, the
biggest of 49, 0/48 historical episodes match it).

WHY A SECOND REANALYSIS, AND WHAT THIS TESTS (the sharp version).
Common-mode trajectory error (a fixed integrator convention, a systematic bias shared
by every episode) CANCELS in the cross-episode ranking, because all 48 historical
episodes AND March run through the identical ERA5-driven RK4 integrator. What does NOT
cancel is REGIME-DEPENDENT error: March's inflow samples the deepest tropical
convection (10-11 N), exactly where ERA5's *parameterized* omega fails differently
than in the mid-latitude episodes March is ranked against. So the one test that matters
is: re-run the SAME integrator on an INDEPENDENTLY-PRODUCED omega (a second reanalysis)
and ask whether March's rank-1 survives. If it does, the ranking is not an ERA5-omega
artifact. If March collapses toward the pack, the single surviving result was
instrument-limited. (An isentropic / LAGRANTO run is an alternative independent method;
JRA-3Q anl_p125 is the cheapest independent *omega* available on glade -- see
get_jra3q_trajectory_fields.py.)

WHAT THIS SCRIPT DOES.
Source-agnostic: it reuses the VALIDATED integrator/run_group from
population_trajectory_ensemble.ipynb (exact same seed design, 25 seeds @400 hPa) and
runs it on whatever field files a MANIFEST points to -- ERA5 (self-test) or a second
reanalysis fetched into the identical schema. It then:
  (1) computes each episode's 400-hPa episode-mean dtheta under the 2nd source,
  (2) merges against the ERA5 result (population_trajectory_summary_n48.csv),
  (3) reports March's RANK under the 2nd source, its margin over the next-highest,
      and the Spearman rank-correlation of episode-mean dtheta between the two sources.

MANIFEST (CSV): columns case_label, seed_time (YYYY-MM-DD), field_file [, n_per_side].
The decisive cheap subset is March + the ERA5 runner-up (2015-02-11, 13.6 K) + a couple
of net-cooling controls; run --all once the full 48-episode 2nd-reanalysis fetch exists.

SELF-TEST (validates the driver before any new fetch):
  python reanalysis_crosscheck_ranking.py --selftest
  # points March/LateFeb at the existing ERA5 trajectory_fields_202602-202604.nc and
  # must reproduce March ~= 18.14 K (then Spearman vs ERA5 = 1.0 by construction).

REAL RUN:
  python reanalysis_crosscheck_ranking.py --manifest jra3q_manifest.csv --source jra3q

COST/SAFETY: each episode reads one field file + builds interpolators (peak RAM
~16-20 GB for ERA5-size files; JRA-3Q 1.25/6-hourly files are far smaller). Run on a
Casper compute node. The integrator is reused verbatim -- no numerics are re-derived.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
# reuse the integrator loader + constants from the convergence script (which already
# exec's the notebook's function/constant cells and stops before the n=48 driver cell)
from robustness_trajectory_convergence import load_notebook_namespace, NB_PATH, SEED_LEVEL  # noqa: E402

DATA_DIR = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
ERA5_SUMMARY = DATA_DIR / 'population_trajectory_summary_n48.csv'
OUT_DIR = SCRIPT_DIR.parent / 'research_review'
MARCH_LABEL = 'march_day5'


def assert_field_schema(field_file):
    """Guard the integrator's assumptions before a (possibly 48-episode) run: the
    field file must carry u/v/w/t/q on the 11 FETCH_LEVELS, with w in Pa/s (same as
    ERA5 omega). A silent schema/units mismatch in a future 2nd-reanalysis fetch would
    otherwise corrupt the whole ranking. Cheap header-only check (no data load)."""
    import xarray as xr
    with xr.open_dataset(field_file, engine='netcdf4') as ds:
        missing = [v for v in ('u', 'v', 'w', 't', 'q') if v not in ds.data_vars]
        assert not missing, f'{Path(field_file).name} missing vars {missing}'
        assert ds.sizes.get('level') == 11, f'{Path(field_file).name} has {ds.sizes.get("level")} levels, expected 11'
        wunits = str(ds['w'].attrs.get('units', '')).lower().replace(' ', '')
        assert wunits in ('pas-1', 'pa/s', ''), f'w units {wunits!r} not Pa/s (ERA5-omega) in {Path(field_file).name}'


def run_episode(ns, case_label, seed_time, field_file, n_per_side):
    """Run the validated integrator for one episode; return per-seed 400-hPa rows."""
    assert_field_schema(field_file)
    out_rows = []
    case = {'case_label': case_label,
            'seed_time': pd.Timestamp(seed_time),
            'levels': {SEED_LEVEL: n_per_side}}
    ns['run_group'](Path(field_file), [case], out_rows)
    df = pd.DataFrame(out_rows)
    return df[df['level'] == SEED_LEVEL].copy()


def episode_mean_dtheta(df):
    return float(df['dtheta'].mean())


def selftest_manifest():
    """March + Late Feb pointed at the existing ERA5 field file -- must reproduce ~18.14 K."""
    f = str(DATA_DIR / 'trajectory_fields_202602-202604.nc')
    return pd.DataFrame([
        dict(case_label=MARCH_LABEL, seed_time='2026-03-16', field_file=f, n_per_side=5),
        dict(case_label='latefeb_day5', seed_time='2026-02-25', field_file=f, n_per_side=5),
    ])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--manifest', help='CSV: case_label,seed_time,field_file[,n_per_side]')
    ap.add_argument('--source', default='source2', help='label for the 2nd reanalysis (e.g. jra3q)')
    ap.add_argument('--selftest', action='store_true',
                    help='run March/LateFeb on the existing ERA5 file; expect March ~= 18.14 K')
    ap.add_argument('--out', default=None)
    args = ap.parse_args()

    if args.selftest:
        manifest = selftest_manifest()
        args.source = 'ERA5-selftest'
    elif args.manifest:
        manifest = pd.read_csv(args.manifest)
        if 'n_per_side' not in manifest:
            manifest['n_per_side'] = 5
    else:
        ap.error('pass --manifest <csv> or --selftest')

    print(f'Loading integrator namespace from {NB_PATH.name} ...', flush=True)
    ns = load_notebook_namespace(NB_PATH)

    rows = []
    for r in manifest.itertuples():
        print(f'[{args.source}] {r.case_label} seed {r.seed_time} <- {Path(r.field_file).name}', flush=True)
        try:
            df = run_episode(ns, r.case_label, r.seed_time, r.field_file, int(r.n_per_side))
            rows.append(dict(case=r.case_label, src_dtheta=round(episode_mean_dtheta(df), 3),
                             n_seeds=len(df), src_min_lat=round(float(df['min_lat'].mean()), 2)))
        except Exception as e:  # keep going; a missing/short file shouldn't kill the sweep
            print(f'   !! failed: {e}', flush=True)
            rows.append(dict(case=r.case_label, src_dtheta=np.nan, n_seeds=0, src_min_lat=np.nan))
    src = pd.DataFrame(rows)

    # merge against ERA5 episode-mean dtheta
    era = pd.read_csv(ERA5_SUMMARY)
    era400 = era[era.level == 400].groupby('case').dtheta.mean().reset_index()
    era400 = era400.rename(columns={'dtheta': 'era5_dtheta'})
    merged = src.merge(era400, on='case', how='left')

    OUT_DIR.mkdir(exist_ok=True)
    out = Path(args.out) if args.out else OUT_DIR / f'reanalysis_crosscheck_{args.source}.csv'
    merged.to_csv(out, index=False)

    print('\n==== per-episode dtheta: 2nd source vs ERA5 ====')
    print(merged.sort_values('src_dtheta', ascending=False).to_string(index=False))

    valid = merged.dropna(subset=['src_dtheta'])
    print('\n==== VERDICT ====')
    if MARCH_LABEL in set(valid.case) and len(valid) > 1:
        march_src = float(valid.loc[valid.case == MARCH_LABEL, 'src_dtheta'].iloc[0])
        others = valid[valid.case != MARCH_LABEL]
        rank = int((valid.src_dtheta > march_src).sum()) + 1
        nexthi = float(others.src_dtheta.max())
        print(f'Under {args.source}: March 400-hPa episode-mean dtheta = {march_src:.2f} K, '
              f'rank {rank} of {len(valid)} tested; next-highest = {nexthi:.2f} K '
              f'(margin {march_src - nexthi:+.2f} K).')
        print(f'March rank-1 under {args.source}: {"SURVIVES" if rank == 1 else "DOES NOT SURVIVE"}.')
    if valid[['src_dtheta', 'era5_dtheta']].dropna().shape[0] >= 3:
        rho, p = spearmanr(valid.src_dtheta, valid.era5_dtheta, nan_policy='omit')
        print(f'Spearman rank-corr of episode-mean dtheta ({args.source} vs ERA5), '
              f'n={valid.dropna(subset=["era5_dtheta"]).shape[0]}: rho={rho:.3f}, p={p:.3g} '
              '(1.0 expected for the ERA5 self-test).')
    print(f'CSV -> {out}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
