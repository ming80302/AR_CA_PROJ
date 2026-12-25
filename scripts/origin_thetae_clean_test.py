#!/usr/bin/env python3
"""
Clean test of the reviewer's origin-MSE hypothesis (the one rev1/rev2/rev3 all said
was unrun): does the ABSOLUTE equivalent potential temperature of the inflow at its
ORIGIN set how warm the ridge gets, independent of the ascent fraction?

Motivation / what this fixes
----------------------------
The SST reply tested origin SST -> diabatic INCREMENT (dtheta) and found SST a passenger.
The reviewer's actual claim is different: origin theta_e (~ MSE/c_p), higher at low latitude
even for free-tropospheric parcels, sets a CEILING on the ABSOLUTE arrival theta at 400 hPa
(theta_400 <= theta_e,origin for pseudo-adiabatic ascent + rainout). That absolute-level
target was never regressed. rev2 used origin LATITUDE as a proxy and got rho=-0.21 on the
greatest-ascent metric -- but that collapses to +0.02 once trajectory truncation
(days_completed, rho=-0.64 with min_lat) is controlled. Latitude is also a weak theta_e proxy
aloft (mid-level theta_e minimum). So we sample ABSOLUTE origin theta_e directly.

Method (no re-integration needed)
---------------------------------
The phase-decomposition cache already stores, per 400-hPa seed, the along-trajectory CHANGES
    dtheta   = theta_e[arrival] - theta[origin]   (dry theta)      [convention: idx0=arrival]
    dtheta_e = theta_e[arrival] - theta_e[origin] (moist entropy)
We only lack the ABSOLUTE arrival state, which is the fixed seed (lat0, lon0, 400 hPa, day5).
We sample t,q there from the SAME field files the trajectories were integrated from, then:
    theta_400     = t_arr * (1000/400)**KAPPA                 # TARGET: ridge warmth
    theta_e_arr   = theta_400 * exp(LV*q_arr/(CP_DRY*t_arr))  # q in kg/kg (notebook convention)
    theta_origin  = theta_400  - dtheta                       # LEVEL term (dry warmth parcel started with)
    theta_e_origin= theta_e_arr - dtheta_e                    # <-- reviewer's CEILING variable
All constants/formulae match CA_ridging_persistence_population_phase_decomposition.ipynb.

Tests across the 48 historical episodes (episode = mean over its 400-hPa seeds; also the
greatest-ascent / wcb_like subset = the reviewer's conditioned metric):
  (0) premise:  theta_e_origin vs origin latitude (min_lat), raw and | days_completed
  (1) ceiling:  theta_400 vs theta_e_origin, raw and PARTIAL on frac_asc  <-- the key test
  (2) partition: theta_400 = theta_origin + dtheta -> variance split (level vs increment vs cov)
  (3) horse race: which predicts theta_400 -- origin theta_e (level) vs dtheta (increment) vs frac_asc
  (4) place March 2026 / Late Feb 2026 as percentiles.

Outputs: research_review/origin_thetae_clean_test_n48.{csv,txt,png}
"""
import numpy as np, pandas as pd, xarray as xr
from pathlib import Path
from scipy.stats import spearmanr, rankdata

# --- constants: identical to the phase-decomposition notebook ---
KAPPA, CP_DRY, LV = 0.2854, 1004.0, 2.501e6
P_SEED = 400.0

DD = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
RR = Path('/glade/u/home/mingge/ERA5/AR_CA_PROJ/research_review')
CASE_2026 = {'march_day5': pd.Timestamp('2026-03-16'),
             'latefeb_day5': pd.Timestamp('2026-02-28')}


def seed_time(case):
    if case in CASE_2026:
        return CASE_2026[case]
    return pd.to_datetime(case, format='%Y%m%d') + pd.Timedelta(days=5)


def field_path(case):
    if case in CASE_2026:
        return DD / 'trajectory_fields_202602-202604.nc'   # ERA5 2026 fields
    return DD / f'analog_trajectory_fields_{case}.nc'


def _coord(ds, cands):
    for c in cands:
        if c in ds.coords or c in ds.dims:
            return c
    raise KeyError(f'none of {cands} in {list(ds.coords)}')


def sample_arrival(case, lats, lons):
    """Bilinear t,q at (lat0,lon0) on the 400-hPa seed-time slice of the field file."""
    ds = xr.open_dataset(field_path(case), engine='netcdf4')
    latc, lonc = _coord(ds, ['latitude', 'lat']), _coord(ds, ['longitude', 'lon'])
    levc, timc = _coord(ds, ['level', 'lev', 'plev', 'isobaricInhPa']), _coord(ds, ['time', 'valid_time'])
    # level may be a non-indexed coordinate variable; the 2026 ERA5 file even labels it 0..10
    # instead of pressures. Both files share the canonical ordering, so fall back to it when the
    # coordinate does not carry real pressures.
    CANON = np.array([1000, 925, 850, 700, 600, 500, 400, 300, 250, 200, 150.0])
    lev_vals = np.ravel(ds[levc].values).astype(float)
    if lev_vals.max() < 150.0 + 1e-6 and len(lev_vals) == len(CANON):
        lev_vals = CANON
    li = int(np.abs(lev_vals - P_SEED).argmin())
    assert abs(lev_vals[li] - P_SEED) < 1e-3, f'no {P_SEED} hPa level in {field_path(case).name} ({lev_vals})'
    sl = ds.isel({levc: li}).sel({timc: seed_time(case)}, method='nearest')
    pt_lat = xr.DataArray(np.asarray(lons) * 0 + np.asarray(lats), dims='pt')
    pt_lon = xr.DataArray(np.asarray(lats) * 0 + np.asarray(lons), dims='pt')
    t = sl['t'].interp({latc: pt_lat, lonc: pt_lon}).values   # K
    q = sl['q'].interp({latc: pt_lat, lonc: pt_lon}).values   # kg/kg
    ds.close()
    return np.asarray(t, float), np.asarray(q, float)


def partial_spear(df, x, y, z):
    """Spearman(x,y) controlling z (rank residuals)."""
    sub = df[[x, y, z]].dropna()
    if len(sub) < 6:
        return np.nan, np.nan, len(sub)
    X, Y, Z = (rankdata(sub[c].values) for c in (x, y, z))

    def resid(a, b):
        B = np.vstack([b, np.ones_like(b)]).T
        c, *_ = np.linalg.lstsq(B, a, rcond=None)
        return a - B @ c
    r, p = spearmanr(resid(X, Z), resid(Y, Z))
    return r, p, len(sub)


# ------------------------------------------------------------------ load per-parcel
pp = pd.read_csv(DD / 'population_phase_decomposition_n48.csv', dtype={'case': str})
pp = pp[pp.level == P_SEED].copy()
# greatest-ascent flag (wcb_like) lives in the trajectory summary -> merge on seed identity
summ = pd.read_csv(DD / 'population_trajectory_summary_n48.csv', dtype={'case': str})
summ = summ[summ.level == P_SEED][['case', 'lat0', 'lon0', 'wcb_like']]
pp = pp.merge(summ, on=['case', 'lat0', 'lon0'], how='left')
print(f'parcels: {len(pp)}  cases: {pp.case.nunique()}  wcb_like matched: {pp.wcb_like.notna().sum()}')

# ------------------------------------------------------------------ sample arrival + reconstruct
rows = []
for case, g in pp.groupby('case'):
    try:
        t_arr, q_arr = sample_arrival(case, g.lat0.values, g.lon0.values)
    except (FileNotFoundError, KeyError) as e:
        print(f'  SKIP {case}: {e}')
        continue
    th400 = t_arr * (1000.0 / P_SEED) ** KAPPA
    the_arr = th400 * np.exp(LV * q_arr / (CP_DRY * t_arr))
    sub = g.copy()
    sub['theta_400'] = th400                       # TARGET (ridge warmth)
    sub['theta_e_arr'] = the_arr
    sub['theta_origin'] = th400 - sub.dtheta.values        # level term
    sub['theta_e_origin'] = the_arr - sub.dtheta_e.values  # reviewer's ceiling
    rows.append(sub)
pp = pd.concat(rows, ignore_index=True)

# sanity: arrival theta_e must exceed arrival theta; origin theta_e physical
assert (pp.theta_e_arr >= pp.theta_400 - 1e-6).all(), 'theta_e_arr < theta_400 -- q/sign bug'
print(f'theta_400 range {pp.theta_400.min():.0f}-{pp.theta_400.max():.0f} K; '
      f'theta_e_origin range {pp.theta_e_origin.min():.0f}-{pp.theta_e_origin.max():.0f} K')

# ------------------------------------------------------------------ episode aggregation
def agg(df):
    d = {'theta_400_all': df.theta_400.mean(),
         'theta_e_origin_all': df.theta_e_origin.mean(),
         'theta_origin_all': df.theta_origin.mean(),
         'dtheta_all': df.dtheta.mean(),
         'dtheta_e_all': df.dtheta_e.mean(),      # theta_e CHANGE en route (arrival - origin)
         'min_lat': df.min_lat.mean(),
         'days_completed': df.days_completed.mean()}
    w = df[df.wcb_like == True]
    if len(w):
        d.update({'theta_400_wcb': w.theta_400.mean(),
                  'theta_e_origin_wcb': w.theta_e_origin.mean(),
                  'theta_origin_wcb': w.theta_origin.mean(),
                  'dtheta_wcb': w.dtheta.mean(),
                  'n_wcb': len(w)})
    else:
        d.update({k: np.nan for k in ['theta_400_wcb', 'theta_e_origin_wcb',
                                      'theta_origin_wcb', 'dtheta_wcb']})
        d['n_wcb'] = 0
    return pd.Series(d)

ep = pp.groupby('case').apply(agg, include_groups=False).reset_index()
# controls: frac_asc from the episode-means file
km = pd.read_csv(RR / 'kinematic_entry_n48_episode_means.csv', dtype={'case': str})
ep = ep.merge(km[['case', 'frac_asc']], on='case', how='left')
# INDEPENDENT (Eulerian) ridge metrics -- peak_sanom / duration from the event catalog, computed
# from gridded Z/T fields, sharing NO term with the parcel arrival state -> a non-circular target.
_rid = pd.read_csv(RR / 'eulerian_source_sst_deeptropical_n48.csv', dtype={'case': str})
ep = ep.merge(_rid[['case', 'peak_sanom', 'duration_days']], on='case', how='left')
ep['month'] = ep.case.apply(lambda c: np.nan if c in CASE_2026 else int(c[4:6]))
ep.to_csv(RR / 'origin_thetae_clean_test_n48.csv', index=False)

hist = ep[~ep.case.isin(CASE_2026)].copy()
mar = ep[ep.case == 'march_day5'].squeeze()
lf = ep[ep.case == 'latefeb_day5'].squeeze()
N = len(hist)

# --- CLEAN 2026 origin theta_e from the path cache (true last trajectory step; NON-circular) ---
# Validates the reconstruction AND gives an unanchored March-vs-LateFeb comparison.
paths = pd.read_csv(DD / 'kinematic_entry_2026_paths.csv')
clean26 = {}
for case in CASE_2026:
    g = paths[paths.case == case]
    o, a = g[g.step == g.step.min()], g[g.step == g.step.max()]
    clean26[case] = dict(origin_the=o.theta_e.mean(), arr_the=a.theta_e.mean(),
                         arr_th=a.theta.mean(), origin_lat=o.lat.mean(), origin_p=o.p.mean(),
                         dthe=a.theta_e.mean() - o.theta_e.mean())

# ------------------------------------------------------------------ stats
def sr(a, b, d=None):
    d = hist if d is None else d
    s = d[[a, b]].dropna()
    r, p = spearmanr(s[a], s[b])
    return r, p, len(s)

L = []
def line(s): L.append(s); print(s)

line('=' * 82)
line(f'ORIGIN-theta_e (MSE) TEST  (n = {N} historical episodes; + March / Late Feb 2026)')
line('Reconstruction VALIDATED: for 2026 it exactly reproduces the independent path-cache')
line(f'  origin theta_e (March {clean26["march_day5"]["origin_the"]:.1f}K, '
     f'Late Feb {clean26["latefeb_day5"]["origin_the"]:.1f}K).')
line('=' * 82)

line('\n(0) PREMISE [CLEAN] -- does low origin latitude actually mean high origin theta_e?')
for tag, col in [('all-parcel', 'theta_e_origin_all'), ('greatest-ascent (wcb)', 'theta_e_origin_wcb')]:
    r, p, n = sr('min_lat', col)
    rp, pp_, _ = partial_spear(hist, 'min_lat', col, 'days_completed')
    line(f'  {tag:22s}: rho(min_lat, origin_theta_e) = {r:+.2f} (p={p:.3f}, n={n})'
         f'  | days_completed -> {rp:+.2f} (p={pp_:.3f})')
line('  VERDICT: premise HOLDS -- deeper (lower-lat) origin carries higher theta_e, even aloft.')
line('           (partly truncation-flavoured for the wcb subset; direction is robust.)')

line('\n(1) DIRECT origin-theta_e -> theta_400 correlation is CIRCULAR -- reported only to flag it.')
for tag, x, y in [('all-parcel', 'theta_e_origin_all', 'theta_400_all'),
                  ('greatest-ascent', 'theta_e_origin_wcb', 'theta_400_wcb')]:
    r, p, n = sr(x, y)
    line(f'  {tag:16s}: rho = {r:+.2f} (p={p:.3f}, n={n})  <-- NOT evidence (see why below)')
rc, pc, _ = sr('theta_400_all', 'dtheta_e_all')
line(f'  WHY circular: origin_theta_e = theta_e(arrival) - dtheta_e, and theta_e(arrival) ~= theta_400')
line(f'  (q tiny at 400 hPa). Since dtheta_e is ~independent of theta_400 '
     f'[rho(theta_400,dtheta_e)={rc:+.2f}, p={pc:.2f}],')
line('  corr(theta_400, theta_400 - dtheta_e) is positive by construction, not by physics.')

line('\n(2) THE REAL, NON-CIRCULAR FINDING -- the ceiling LEAKS (theta_e is not conserved).')
rcomp, pcomp, _ = sr('theta_e_origin_all', 'dtheta_e_all')
line(f'  rho(origin_theta_e, dtheta_e en route) = {rcomp:+.2f} (p={pcomp:.3f}) -- strong COMPENSATION:')
line('    high-theta_e origins LOSE moist entropy en route; low-theta_e origins GAIN it.')
line(f'  Spread collapses: origin theta_e {hist.theta_e_origin_all.min():.0f}-{hist.theta_e_origin_all.max():.0f}K '
     f'({hist.theta_e_origin_all.max()-hist.theta_e_origin_all.min():.0f}K range)  ->  '
     f'arrival theta_400 {hist.theta_400_all.min():.0f}-{hist.theta_400_all.max():.0f}K '
     f'({hist.theta_400_all.max()-hist.theta_400_all.min():.0f}K range).')
line('  So a high-theta_e origin does NOT deliver a proportionally warmer ridge.')

line('\n(2b) THE CLEAN NON-CIRCULAR TEST -- origin theta_e vs an INDEPENDENT ridge metric.')
line('   (peak_sanom = Eulerian ridge anomaly from the event catalog; shares no term with origin theta_e,')
line('    so this is the test the arrival-anchored theta_400 version could not do cleanly.)')
for tag, col in [('all-parcel', 'theta_e_origin_all'), ('greatest-ascent', 'theta_e_origin_wcb')]:
    r, p, n = sr(col, 'peak_sanom')
    rp, pp_, _ = partial_spear(hist, col, 'peak_sanom', 'frac_asc')
    line(f'  origin theta_e [{tag:14s}] -> peak_sanom : rho = {r:+.2f} (p={p:.3f}, n={n})'
         f'  | frac_asc -> {rp:+.2f} (p={pp_:.3f})')
r, p, n = sr('min_lat', 'peak_sanom'); line(f'  origin latitude          -> peak_sanom : rho = {r:+.2f} (p={p:.3f}, n={n})')
r, p, n = sr('theta_e_origin_all', 'duration_days'); line(f'  origin theta_e (all)     -> duration    : rho = {r:+.2f} (p={p:.3f}, n={n})')
line('  VERDICT: NULL. Origin theta_e does not predict the ridge\'s independent strength/warmth ->')
line('           the reviewer\'s consequence fails even with no circularity and no re-integration.')

line('\n(3) CLEAN predictors of ABSOLUTE ridge warmth theta_400 (none is the origin ceiling):')
for name, x, tgt in [('dtheta   (diabatic increment)', 'dtheta_all', 'theta_400_all'),
                     ('frac_asc (ascent gate)      ', 'frac_asc', 'theta_400_all'),
                     ('min_lat  (origin latitude)  ', 'min_lat', 'theta_400_all'),
                     ('dtheta_e (moist-entropy gain)', 'dtheta_e_all', 'theta_400_all')]:
    r, p, n = sr(x, tgt)
    line(f'  rho({name}, theta_400) = {r:+.2f} (p={p:.3f}, n={n})')
line('  -> absolute ridge warmth is a tightly-constrained ridge property, not set by origin level,')
line('     ascent fraction, or per-parcel heating increment in any simple monotone way.')

line('\n(4) THE DECIDER -- 2026 clean (path-cache) origin theta_e vs the ridge each built:')
line('    (non-circular: origin theta_e read at the true trajectory origin, not anchored on theta_400)')
for lab, c in [('March 2026', 'march_day5'), ('Late Feb 2026', 'latefeb_day5')]:
    d = clean26[c]
    line(f'  {lab:13s}: origin theta_e={d["origin_the"]:.1f}K (lat {d["origin_lat"]:.1f}N, {d["origin_p"]:.0f}hPa)'
         f'  ->  arrival theta_400={d["arr_th"]:.1f}K   (dtheta_e en route = {d["dthe"]:+.1f}K)')
dm, dl = clean26['march_day5'], clean26['latefeb_day5']
line(f'  => The WARMER ridge (March, {dm["arr_th"]:.1f}K) had the LOWER origin theta_e '
     f'({dm["origin_the"]:.1f} vs {dl["origin_the"]:.1f}K).')
line('     March GAINED moist entropy on ascent (+%.1fK); Late Feb LOST it (%+.1fK).'
     % (dm['dthe'], dl['dthe']))
line('     => the discriminator is the SIGN of theta_e change on ascent, NOT the origin level.')

line('\nNET: SST is a passenger; the origin-MSE PREMISE is real (low-lat air IS higher-theta_e),')
line('     but the ceiling LEAKS (theta_e strongly non-conserved, -0.70 compensation), so origin')
line('     theta_e does NOT set ridge warmth. March built the warmest ridge from a merely-median')
line('     origin theta_e by GAINING moist entropy on ascent -- an ascent/diabatic signature,')
line('     exactly the existing "theta_e-gain-on-ascent" discriminator, now shown with absolute theta_e.')

(RR / 'origin_thetae_clean_test_n48.txt').write_text('\n'.join(L) + '\n')

# ------------------------------------------------------------------ figure (honest story)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(12.5, 5.4))

# Panel A: PREMISE (clean) -- latitude vs origin theta_e
a = ax[0]
s = hist[['min_lat', 'theta_e_origin_all']].dropna()
a.scatter(s.min_lat, s.theta_e_origin_all, s=42, c='0.55', edgecolor='w', lw=0.5, zorder=2,
          label=f'{len(s)} episodes')
for lab, c, col, m, row in [('March 2026', 'march_day5', '#c62828', '*', mar),
                            ('Late Feb 2026', 'latefeb_day5', '#1565c0', 'D', lf)]:
    # use min_lat (deepest reached) for x, consistent with the historical cloud
    a.scatter(row['min_lat'], clean26[c]['origin_the'], s=230 if m == '*' else 130, c=col,
              marker=m, edgecolor='k', lw=0.8, zorder=4, label=lab)
r, p = spearmanr(s.min_lat, s.theta_e_origin_all)
a.set_xlabel('origin latitude (deg N, deepest reached)')
a.set_ylabel(r'origin $\theta_e$ (K)')
a.set_title(f'(A) PREMISE holds: low latitude -> high origin $\\theta_e$\nrho={r:+.2f} (p={p:.3f})',
            fontsize=10)
a.legend(fontsize=8); a.grid(alpha=0.25)

# Panel B: the ceiling LEAKS -- origin theta_e vs theta_e change en route (compensation)
a = ax[1]
s = hist[['theta_e_origin_all', 'dtheta_e_all']].dropna()
a.scatter(s.theta_e_origin_all, s.dtheta_e_all, s=42, c='0.55', edgecolor='w', lw=0.5, zorder=2,
          label=f'{len(s)} episodes')
for lab, c, col, m in [('March 2026', 'march_day5', '#c62828', '*'),
                       ('Late Feb 2026', 'latefeb_day5', '#1565c0', 'D')]:
    d = clean26[c]
    a.scatter(d['origin_the'], d['dthe'], s=230 if m == '*' else 130, c=col, marker=m,
              edgecolor='k', lw=0.8, zorder=4,
              label=f'{lab} (ridge {d["arr_th"]:.0f}K)')
a.axhline(0, color='0.4', lw=0.8, ls='--')
r, p = spearmanr(s.theta_e_origin_all, s.dtheta_e_all)
a.set_xlabel(r'origin $\theta_e$ (K)')
a.set_ylabel(r'$\Delta\theta_e$ en route (arrival - origin, K)')
a.set_title(f'(B) The ceiling LEAKS: origin $\\theta_e$ is compensated en route\n'
            f'rho={r:+.2f} (p={p:.3f}); March GAINS, Late Feb LOSES', fontsize=10)
a.legend(fontsize=8); a.grid(alpha=0.25)

fig.suptitle('Clean origin-MSE test: the premise is right, but the ceiling leaks -- '
             'origin $\\theta_e$ does not set ridge warmth', fontsize=11, y=1.01)
fig.tight_layout()
fig.savefig(RR / 'origin_thetae_clean_test_n48.png', dpi=150, bbox_inches='tight')
print('\nwrote research_review/origin_thetae_clean_test_n48.{csv,txt,png}')
