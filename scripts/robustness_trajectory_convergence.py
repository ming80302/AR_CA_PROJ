#!/usr/bin/env python
"""
Robustness check (B): is the March-2026 400-hPa diabatic-warming headline (18.1 K,
"0 of 48", the project's central discriminator) stable to the trajectory-integration
choices, and is its magnitude physically consistent with the moisture it loses?

Motivation (rev_1 point 3 / rev_2 "single biggest weakness"): the 18.1 K is a net
Lagrangian d(theta) along 10-day kinematic RK4 back-trajectories. That equals
accumulated diabatic heating only insofar as the kinematic trajectory + theta/p
interpolation are accurate, and NO sensitivity/convergence test was ever reported.
An independent 3-D diabatic-heating / temperature-tendency field is NOT available in
the archive this project uses (ds633.0 e5.oper.an.pl carries no such variable), so a
true external theta-budget cross-check cannot be done here. This script does the two
checks that ARE possible with the existing field file:

  1. CONVERGENCE SWEEP (March only): re-run the same seeds with perturbed
     - integration timestep dt_minutes in {10, 20, 40}
     - trajectory length n_days in {8, 10, 12}
     - seeding density K per side in {5, 7, 10}  (K*K seeds at 400 hPa)
     one knob at a time around the baseline (dt=20, n_days=10, K=5), and report how
     much mean d(theta) and mean min_lat move. A result that swings wildly is a
     numerical artifact; one that holds is physical.

  2. INTERNAL CONDENSATIONAL-HEATING CONSISTENCY (not a budget, an order-of-magnitude
     plausibility bound): compare the Lagrangian d(theta) to the warming that the
     observed moisture loss d(q) could supply by condensation alone,
         dtheta_LH ~= (Lv/cp) * (-dq) * (p0/p_mean)^kappa
     If dtheta is comparable to dtheta_LH the warming is consistent with latent-heat
     release; if dtheta substantially EXCEEDS it, an additional (radiative / mixing /
     interpolation-error) source is implied and the "latent-heat" label is incomplete.
     Report this as the RATIO OF ENSEMBLE MEANS (dtheta_over_LH_ratio_of_means),
     not a mean of per-seed ratios: the latter is dominated by seeds whose |dq| -> 0
     blow the denominator up (that artifact read 3.7; the ratio-of-means is ~1.2-1.7).
     A floored median per-seed ratio is also reported as a distribution cross-check.

It reuses the VALIDATED integrator/run_group from
notebooks/CA_ridging_persistence_population_trajectory_ensemble.ipynb by exec'ing only
the cells that define constants and functions (it stops BEFORE the cell that runs the
full n=48 loop / writes the summary CSV), then calls run_group for march_day5 only.

COST / SAFETY: each run reads the full ~13 GB field file (trajectory_fields_202602-202604.nc)
and builds 5 RegularGridInterpolators; peak RAM ~16-20 GB; the full sweep is ~8 runs.
Run on a Casper compute node, NOT a login node. Start with --smoke (one baseline run,
must reproduce ~18.14 K mean d(theta)) before committing to the full --sweep.

Usage:
    python robustness_trajectory_convergence.py --smoke      # 1 baseline run, self-check
    python robustness_trajectory_convergence.py --sweep      # full convergence sweep
    python robustness_trajectory_convergence.py --sweep --dt 10,20,40 --ndays 8,10,12 --dens 5,7,10
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
NB_PATH = SCRIPT_DIR.parent / 'notebooks' / 'CA_ridging_persistence_population_trajectory_ensemble.ipynb'

# physical constants for the condensational-heating bound (match the notebook: KAPPA=0.2854)
LV = 2.501e6      # J/kg latent heat of vaporization
CP = 1004.0       # J/kg/K dry air
KAPPA = 0.2854
P0 = 1000.0       # hPa
SEED_LEVEL = 400.0

BASELINE = dict(dt_minutes=20, n_days=10, dens=5)


def load_notebook_namespace(nb_path):
    """Exec the notebook's constant/function-defining code cells into a fresh namespace,
    stopping before the driver cell (the one that *calls* run_group at module level).
    Returns the populated namespace dict.
    """
    import json
    nb = json.loads(Path(nb_path).read_text())
    ns = {'__name__': '__nb_extract__'}
    executed = 0
    for cell in nb.get('cells', []):
        if cell.get('cell_type') != 'code':
            continue
        src = ''.join(cell.get('source', []))
        # the driver cell CALLS run_group(...) at top level but does not DEFINE it
        is_driver = ('run_group(' in src) and ('def run_group' not in src)
        if is_driver:
            break
        # skip any stray cell that would write the real summary CSV
        if 'SUMMARY_CSV' in src and 'to_csv' in src:
            break
        exec(compile(src, f'<nb_cell_{executed}>', 'exec'), ns)
        executed += 1
    for name in ('run_group', 'integrate_ensemble', 'DATA_DIR'):
        if name not in ns:
            raise RuntimeError(f'expected name {name!r} not defined after exec of '
                               f'{executed} cells -- notebook structure may have changed')
    return ns


def patch_integration(ns, dt_minutes, n_days):
    """Force run_group's internal integrate_ensemble call to use the chosen dt/length.
    run_group resolves integrate_ensemble from the exec namespace globals at call time,
    so rebinding the name here overrides the hard-coded kwargs inside run_group.
    """
    orig = ns['_integrate_ensemble_orig'] = ns.get('_integrate_ensemble_orig', ns['integrate_ensemble'])

    def patched(*args, **kwargs):
        kwargs['n_days'] = n_days
        kwargs['dt_minutes'] = dt_minutes
        return orig(*args, **kwargs)

    ns['integrate_ensemble'] = patched


def run_one(ns, dt_minutes, n_days, dens, field_file, seed_time):
    """One March-only run; returns per-seed DataFrame at the seed level."""
    patch_integration(ns, dt_minutes, n_days)
    out_rows = []
    case = {'case_label': 'march_day5',
            'seed_time': pd.Timestamp(seed_time),
            'levels': {SEED_LEVEL: dens}}
    # run_group uses file_path.name, so hand it a Path (main passes a str)
    ns['run_group'](Path(field_file), [case], out_rows)
    df = pd.DataFrame(out_rows)
    return df[df['level'] == SEED_LEVEL].copy()


def summarize(df, dt_minutes, n_days, dens):
    dtheta = df['dtheta'].to_numpy(float)
    dq = df['dq_gkg'].to_numpy(float)            # g/kg, (q_seed - q_origin); negative = drying
    # condensational-heating upper bound per seed (use seed level for the (p0/p)^kappa factor)
    exner = (P0 / SEED_LEVEL) ** KAPPA
    dtheta_lh = (LV / CP) * (-dq / 1000.0) * exner   # K
    mean_dtheta = float(np.nanmean(dtheta))
    mean_lh = float(np.nanmean(dtheta_lh))
    # Closure metric = ratio of ENSEMBLE MEANS, NOT the mean of per-seed ratios.
    # The per-seed ratio dtheta/dtheta_lh is dominated by seeds whose |dq| -> 0 blow
    # the denominator toward zero (the old `mean_dtheta_over_LH` read 3.7 this way,
    # a small-denominator artifact). The physically defensible closure is total
    # warming vs. total condensational heating available across the ensemble.
    ratio_of_means = mean_dtheta / mean_lh if mean_lh > 0 else np.nan
    # Distribution-robust cross-check: median per-seed ratio with a denominator floor
    # (drop near-zero-|dq| seeds whose bound is physically meaningless).
    LH_FLOOR_K = 1.0  # K
    with np.errstate(invalid='ignore', divide='ignore'):
        ratio = np.where(dtheta_lh > LH_FLOOR_K, dtheta / dtheta_lh, np.nan)
    median_ratio_floored = float(np.nanmedian(ratio))
    return dict(dt_minutes=dt_minutes, n_days=n_days, dens=dens, n_seeds=len(df),
                mean_dtheta=round(mean_dtheta, 2),
                median_dtheta=round(float(np.nanmedian(dtheta)), 2),
                mean_min_lat=round(float(np.nanmean(df['min_lat'])), 2),
                mean_dq_gkg=round(float(np.nanmean(dq)), 2),
                mean_dtheta_LH_bound=round(mean_lh, 2),
                dtheta_over_LH_ratio_of_means=round(ratio_of_means, 2),
                dtheta_over_LH_median_floored=round(median_ratio_floored, 2))


def parse_list(s):
    return [int(x) for x in s.split(',') if x.strip()]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--smoke', action='store_true', help='one baseline run (self-check vs ~18.14 K)')
    ap.add_argument('--sweep', action='store_true', help='full one-knob-at-a-time convergence sweep')
    ap.add_argument('--dt', default='10,20,40', help='dt_minutes list for the sweep')
    ap.add_argument('--ndays', default='8,10,12', help='n_days list for the sweep')
    ap.add_argument('--dens', default='5,7,10', help='seeds-per-side list for the sweep')
    ap.add_argument('--seed-time', default='2026-03-16', help='March seed day (day5)')
    ap.add_argument('--field-file', default=None,
                    help='override; default = DATA_DIR/trajectory_fields_202602-202604.nc')
    ap.add_argument('--out', default=str(SCRIPT_DIR.parent / 'research_review' /
                                         'trajectory_convergence_march2026.csv'))
    args = ap.parse_args()
    if not (args.smoke or args.sweep):
        ap.error('choose --smoke or --sweep')

    ns = load_notebook_namespace(NB_PATH)
    data_dir = Path(ns['DATA_DIR'])
    field_file = Path(args.field_file) if args.field_file else data_dir / 'trajectory_fields_202602-202604.nc'
    if not field_file.exists():
        ap.error(f'field file not found: {field_file}')

    results = []
    if args.smoke:
        print('[smoke] baseline dt=20 n_days=10 K=5 -- expect mean d(theta) ~= 18.14 K, mean min_lat ~= 10.95 N')
        df = run_one(ns, BASELINE['dt_minutes'], BASELINE['n_days'], BASELINE['dens'],
                     str(field_file), args.seed_time)
        results.append(summarize(df, BASELINE['dt_minutes'], BASELINE['n_days'], BASELINE['dens']))
    else:
        dts, ndays, denss = parse_list(args.dt), parse_list(args.ndays), parse_list(args.dens)
        # baseline first
        combos = [(BASELINE['dt_minutes'], BASELINE['n_days'], BASELINE['dens'])]
        # one knob at a time
        for v in dts:
            combos.append((v, BASELINE['n_days'], BASELINE['dens']))
        for v in ndays:
            combos.append((BASELINE['dt_minutes'], v, BASELINE['dens']))
        for v in denss:
            combos.append((BASELINE['dt_minutes'], BASELINE['n_days'], v))
        seen = set()
        for dt_m, nd, dn in combos:
            key = (dt_m, nd, dn)
            if key in seen:
                continue
            seen.add(key)
            print(f'[sweep] dt={dt_m} n_days={nd} K={dn} ...', flush=True)
            df = run_one(ns, dt_m, nd, dn, str(field_file), args.seed_time)
            results.append(summarize(df, dt_m, nd, dn))

    out = pd.DataFrame(results)
    pd.set_option('display.width', 160)
    print('\nMarch 2026 400-hPa trajectory convergence + condensational-heating consistency')
    print('(dtheta_over_LH_ratio_of_means ~1 => warming consistent with condensation; >>1 => extra source implied.\n'
          ' Use the ratio-of-means column, NOT a mean of per-seed ratios, which small |dq| denominators inflate.)\n')
    print(out.to_string(index=False))
    out.to_csv(args.out, index=False)
    print(f'\nCSV -> {args.out}')

    base = out[(out.dt_minutes == BASELINE['dt_minutes']) & (out.n_days == BASELINE['n_days']) &
               (out.dens == BASELINE['dens'])]
    if len(base):
        b = float(base['mean_dtheta'].iloc[0])
        spread = out['mean_dtheta'].max() - out['mean_dtheta'].min()
        print(f'\nbaseline mean d(theta) = {b:.2f} K; full-sweep range = {spread:.2f} K '
              f'({100 * spread / b:.1f}% of baseline)')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
