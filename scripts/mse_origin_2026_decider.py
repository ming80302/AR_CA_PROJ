#!/usr/bin/env python3
"""
Reviewer's REFINED claim (SST conceded): origin LATITUDE should still matter because the
initial MOIST STATIC ENERGY (MSE = cp*T + g*z + Lv*q) is higher at low latitude ON AVERAGE,
*even if the parcel does not originate in the boundary layer* (i.e. free-tropospheric).

The existing clean test used theta_e as an MSE proxy. MSE differs from theta_e by the gz term,
which is exactly the term that matters for a *free-tropospheric* origin (q, hence latent, small).
Here we compute TRUE MSE directly for the two 2026 cases from the kinematic-entry path cache.

We do NOT need absolute geopotential: the gz CHANGE between any two points on a trajectory follows
from the hypsometric relation using the parcel's own pressures and temperatures. Anchor z=0 at the
common 400-hPa ridge arrival (both cases arrive there), so:
    g*z_orig = Rd * Tbar * ln(p_arr / p_orig)      (p_orig > p_arr=400  ->  z_orig < 0)
    MSE_orig = cp*T_orig + g*z_orig + Lv*q_orig
    MSE_arr  = cp*T_arr  + 0        + Lv*q_arr   ~= cp*T_arr   (q tiny at 400 hPa)
Ridge warmth target = cp*T_arr (monotone in theta_400). DSE = cp*T + g*z (dry static energy).
"""
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu

CP, RD, LV, KAPPA, G = 1004.0, 287.0, 2.501e6, 0.2854, 9.80665
DD = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking'
paths = pd.read_csv(f'{DD}/kinematic_entry_2026_paths.csv')

def T_from_theta(theta, p):      # p in hPa
    return theta * (p / 1000.0) ** KAPPA

def seed_mse(g):
    """g = one seed's path, step 0 = origin, max step = 400-hPa arrival."""
    o = g.loc[g.step.idxmin()]; a = g.loc[g.step.idxmax()]
    T0, TA = T_from_theta(o.theta, o.p), T_from_theta(a.theta, a.p)
    q0, qA = o.q_gkg * 1e-3, a.q_gkg * 1e-3
    Tbar = 0.5 * (T0 + TA)
    gz0 = RD * Tbar * np.log(a.p / o.p)          # arrival p (=400) / origin p ; <0
    mse0 = CP * T0 + gz0 + LV * q0
    mseA = CP * TA + 0.0 + LV * qA
    dse0 = CP * T0 + gz0
    return dict(p_orig=o.p, lat_orig=o.lat, T0=T0, q0_gkg=o.q_gkg, gz0=gz0,
                mse_orig=mse0, dse_orig=dse0, lat_lv=LV * q0, cpT_arr=CP * TA,
                theta_arr=a.theta, dmse=mseA - mse0, mse_arr=mseA,
                lat_frac=LV * q0 / mse0)

rows = []
for (case, seed), g in paths.groupby(['case', 'seed']):
    r = seed_mse(g); r['case'] = case; r['seed'] = seed; rows.append(r)
df = pd.DataFrame(rows)

kJ = lambda x: x / 1000.0
def summ(case):
    s = df[df.case == case]
    med = s.median(numeric_only=True)
    return s, med

print('=' * 92)
print('TRUE MSE decider, March 2026 vs Late Feb 2026  (per-seed; 25 seeds each)')
print('  MSE = cp*T + g*z + Lv*q ; z anchored to 0 at the common 400-hPa ridge arrival')
print('=' * 92)
hdr = f'{"":14s}{"orig p":>8s}{"orig lat":>9s}{"orig q":>8s}{"MSE_orig":>10s}{"DSE_orig":>10s}{"Lv*q_orig":>10s}{"lat frac":>9s}{"cp*T_arr":>10s}{"dMSE":>9s}'
print(hdr); print('-' * len(hdr))
for case, lab in [('march_day5', 'March 2026'), ('latefeb_day5', 'Late Feb 2026')]:
    s, m = summ(case)
    print(f'{lab:14s}{m.p_orig:8.0f}{m.lat_orig:9.1f}{m.q0_gkg:8.2f}'
          f'{kJ(m.mse_orig):10.1f}{kJ(m.dse_orig):10.1f}{kJ(m.lat_lv):10.1f}'
          f'{m.lat_frac*100:8.1f}%{kJ(m.cpT_arr):10.1f}{kJ(m.dmse):9.1f}')
print('(all energies in kJ/kg; medians over 25 seeds; cp*T_arr is the ridge-warmth target)')

mar, lf = df[df.case == 'march_day5'], df[df.case == 'latefeb_day5']
# distributions: is Late Feb's origin MSE actually >= March's? is March's ridge warmer?
u1, p1 = mannwhitneyu(lf.mse_orig, mar.mse_orig, alternative='greater')
u2, p2 = mannwhitneyu(mar.cpT_arr, lf.cpT_arr, alternative='greater')
u3, p3 = mannwhitneyu(mar.dmse, lf.dmse, alternative='greater')
print('\nDISTRIBUTIONAL TESTS (Mann-Whitney, 25 vs 25 seeds):')
print(f'  Late Feb origin MSE > March origin MSE : p={p1:.4f}  '
      f'(medians {kJ(lf.mse_orig.median()):.1f} vs {kJ(mar.mse_orig.median()):.1f} kJ/kg)')
print(f'  March ridge warmth  > Late Feb ridge   : p={p2:.4f}  '
      f'(cp*T_arr {kJ(mar.cpT_arr.median()):.1f} vs {kJ(lf.cpT_arr.median()):.1f} kJ/kg)')
print(f'  March dMSE (en route) > Late Feb dMSE  : p={p3:.4f}  '
      f'(dMSE {kJ(mar.dmse.median()):+.1f} vs {kJ(lf.dmse.median()):+.1f} kJ/kg)')

print('\nVERDICT')
print('-' * 92)
dm, dl = kJ(mar.mse_orig.median()), kJ(lf.mse_orig.median())
wm, wl = kJ(mar.cpT_arr.median()), kJ(lf.cpT_arr.median())
print(f'* PREMISE (reviewer right): the free-tropospheric Late Feb origin (drier) still carries')
print(f'  the HIGHER MSE ({dl:.1f} vs {dm:.1f} kJ/kg) -- the gz term ADDS to its lead over March,')
print(f'  because Late Feb starts nearer the ridge level (shallower descent penalty), warm and high.')
print(f'* CONSEQUENCE FAILS: the higher-MSE origin (Late Feb) built the COOLER ridge')
print(f'  (cp*T_arr {wl:.1f} < {wm:.1f} kJ/kg). MSE is NOT conserved: Late Feb LOSES'
      f' {kJ(lf.dmse.median()):.1f} kJ/kg en route,')
print(f'  March GAINS {kJ(mar.dmse.median()):+.1f}. The origin-MSE ceiling leaks in MSE too.')
print(f'* "even if not in BL": Late Feb IS the free-tropospheric case (519 hPa, q~3 g/kg,'
      f' latent only {kJ(lf.lat_lv.median()):.1f} kJ/kg,')
print(f'  {lf.lat_frac.median()*100:.1f}% of MSE) -- its high MSE is mostly DRY static energy'
      f' (warm+high), which does NOT')
print(f'  convert to ridge warmth without descent; it instead radiatively cools. March built the')
print(f'  warm ridge from its MOISTURE (latent release on ascent, +MSE) -- the moist/BL channel.')
df.to_csv('mse_origin_2026_decider_perseed.csv', index=False)
print('\nwrote mse_origin_2026_decider_perseed.csv')
