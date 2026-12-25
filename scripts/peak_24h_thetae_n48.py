#!/usr/bin/env python3
"""Peak-24h diabatic-heating diagnostic for the 48 historical ridge episodes (+2026).

Reviewer suggestion (2026-12-24): rather than the *net* theta/theta_e change over the whole
back-trajectory (which any cooling leg drags negative), report the *maximum* diabatic heating
over any 24-h window along the parcel path. Premise (to TEST, not assume): every ridge-ending
trajectory experiences some diabatic heating somewhere en route.

Design decisions (from the 2026-12-24 three-way methodological review):
  * theta_e PRIMARY, theta secondary. theta rises in ANY latent-heating ascent, so peak-dtheta
    is near-trivial; theta_e isolates NON-moist-conserving heating. (This re-specifies "diabatic
    heating" to "non-moist-conserving heating" -- stated honestly, not smuggled.)
  * Aggregate across seeds by MEDIAN + IQR (not max): the per-seed metric is already a
    max-over-windows, so a seed-max would double-dip noise.
  * TRUNCATION control by LENGTH-MATCHING, not strict completion. A truncated seed has fewer
    24-h windows -> peak biased low. We give every retained seed the SAME opportunity by taking
    the max over its FINAL 5 days (LM_STEPS) only (where ~98% of the theta_e change sits per the
    phase-decomposition reply), requiring n_steps >= LM_STEPS. We ALSO report the raw full-path
    peak with its window count, so the opportunity-bias magnitude is visible, not assumed away.
  * NOISE FLOOR / NULL. theta_e is ~conserved on moist ascent, so a large peak-dtheta_e on a
    dry-kinematic path is plausibly cross-gradient interpolation error, not a physical pulse.
    null_peak_the = max forward-24h dtheta_e over windows lying ENTIRELY in NON-ascending steps
    (w_mid >= thresh throughout) -- an in-sample estimate of the dry-kinematic noise floor. A
    pulse is only "physical" if peak_the clears this.
  * SEED-RETENTION AUDIT: n_seed vs n_retained (>=LM_STEPS) per episode, incl. March, so a
    length-match cull that preferentially hits one case is visible.

Replicates the EXACT Section-10 integrator of
CA_ridging_persistence_population_phase_decomposition.ipynb (same 5x5 400-hPa seed grid, day5
seed time, RK4/dt=20 min, simplified theta_e = theta*exp(Lv*q/(cp_dry*T))). Validation gate:
per-episode net_the must reproduce kinematic_entry_n48_split.csv to <1e-3 K.

The 2026 pair is taken from cached per-step paths (kinematic_entry_2026_paths.csv) -- no
re-integration -- and run through the identical metrics (those paths carry w, so the null too).

Outputs (research_review/):
  peak24h_thetae_n48_perseed[_pilot].csv
  peak24h_thetae_n48_episode[_pilot].csv
Usage:
  python peak_24h_thetae_n48.py --limit 3   # pilot (~3-4 min): validate net_the vs cache
  python peak_24h_thetae_n48.py             # full 48 (~45 min)
"""
import sys, os, gc, argparse
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from scipy.interpolate import RegularGridInterpolator

REPO = Path(__file__).resolve().parent.parent
DATA_DIR = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
OUT = REPO / 'research_review'

R_EARTH = 6_371_000.0
KAPPA = 0.2854
CA_LAT_S, CA_LAT_N = 32.0, 42.5
CA_LON_W, CA_LON_E = 235.0, 246.0
CP_DRY = 1004.0
LV = 2.501e6
FETCH_LEVELS = [1000.0, 925.0, 850.0, 700.0, 600.0, 500.0, 400.0, 300.0, 250.0, 200.0, 150.0]
DT_MIN = 20
WIN = 72                 # 24 h / 20 min
NDAYS = 10
LM_STEPS = 360           # final 5 days -> length-matched window (equal #windows across seeds)
ASCENT_W_THRESH = -0.05  # Pa/s; same convention as the phase-decomposition notebook


# ---- integrator (verbatim from notebook cell 6) ----
def clip_states(states, t_sec, bounds):
    LAT_MIN, LAT_MAX, LON_MIN, LON_MAX, P_MIN, P_MAX, T_MIN, T_MAX = bounds
    lon_, lat_, p_ = states[:, 0], states[:, 1], states[:, 2]
    return (np.clip(t_sec, T_MIN, T_MAX), np.clip(p_, P_MIN, P_MAX),
            np.clip(lat_, LAT_MIN, LAT_MAX), np.clip(lon_, LON_MIN, LON_MAX))


def velocity_batch(states, t_sec, interp, bounds):
    t_c, p_c, lat_c, lon_c = clip_states(states, t_sec, bounds)
    n = states.shape[0]
    pts = np.column_stack([np.full(n, t_c), p_c, lat_c, lon_c])
    u = interp['u'](pts); v = interp['v'](pts); w = interp['w'](pts)
    lat_rad = np.deg2rad(states[:, 1])
    dlon_dt = u / (R_EARTH * np.cos(lat_rad)) * (180.0 / np.pi)
    dlat_dt = v / R_EARTH * (180.0 / np.pi)
    dp_dt = w / 100.0
    return np.column_stack([dlon_dt, dlat_dt, dp_dt])


def rk4_step_batch(states, t_sec, dt, interp, bounds):
    k1 = velocity_batch(states, t_sec, interp, bounds)
    k2 = velocity_batch(states + 0.5 * dt * k1, t_sec + 0.5 * dt, interp, bounds)
    k3 = velocity_batch(states + 0.5 * dt * k2, t_sec + 0.5 * dt, interp, bounds)
    k4 = velocity_batch(states + dt * k3, t_sec + dt, interp, bounds)
    return states + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)


def in_bounds_batch(states, t_sec, bounds):
    LAT_MIN, LAT_MAX, LON_MIN, LON_MAX, P_MIN, P_MAX, T_MIN, T_MAX = bounds
    lon_, lat_, p_ = states[:, 0], states[:, 1], states[:, 2]
    return ((lon_ >= LON_MIN) & (lon_ <= LON_MAX) & (lat_ >= LAT_MIN) & (lat_ <= LAT_MAX) &
            (p_ >= P_MIN) & (p_ <= P_MAX) & (t_sec >= T_MIN) & (t_sec <= T_MAX))


def integrate_ensemble(seed_states, t_sec0, interp, bounds, n_days=10, dt_minutes=20):
    dt = -dt_minutes * 60.0
    n_steps = int(n_days * 24 * 60 / dt_minutes)
    n = seed_states.shape[0]
    active = np.ones(n, dtype=bool)
    states = seed_states.copy()
    t_sec = t_sec0
    history = [states.copy()]; active_hist = [active.copy()]; t_sec_hist = [t_sec]
    for i in range(n_steps):
        if active.any():
            new_states = rk4_step_batch(states, t_sec, dt, interp, bounds)
            t_sec_next = t_sec + dt
            still_in = in_bounds_batch(new_states, t_sec_next, bounds)
            states = np.where((active & still_in)[:, None], new_states, states)
            active = active & still_in
        t_sec += dt
        history.append(states.copy()); active_hist.append(active.copy()); t_sec_hist.append(t_sec)
    return np.array(history), np.array(active_hist), np.array(t_sec_hist)


# ---- per-seed metrics on a FORWARD-chronological series (index 0 = origin, last = ridge) ----
def seed_metrics(fth, fthe, fw):
    """Returns dict of net/peak/length-matched/null metrics for one forward seed path."""
    n = len(fth)
    out = dict(n_steps=n, days=n * DT_MIN / 60.0 / 24.0,
               net_th=float(fth[-1] - fth[0]), net_the=float(fthe[-1] - fthe[0]))
    # full-path peak (reviewer-literal; opportunity-biased)
    if n > WIN:
        dthe = fthe[WIN:] - fthe[:-WIN]; dth = fth[WIN:] - fth[:-WIN]
        out['peak_the_full'] = float(dthe.max()); out['peak_th_full'] = float(dth.max())
        out['n_windows'] = int(len(dthe))
        # noise-floor null: max dtheta_e over windows wholly inside NON-ascending steps
        wmid = 0.5 * (fw[:-1] + fw[1:])                 # len n-1
        asc = (wmid < ASCENT_W_THRESH).astype(np.int32)  # ascent flag per step-pair
        csum = np.concatenate([[0], np.cumsum(asc)])     # len n
        # window i spans step-pairs [i, i+WIN); clean if no ascent in it
        nasc_in_win = csum[WIN:WIN + len(dthe)] - csum[:len(dthe)]
        clean = nasc_in_win == 0
        out['null_peak_the'] = float(dthe[clean].max()) if clean.any() else np.nan
        out['frac_asc'] = float(asc.mean())
    else:
        out.update(peak_the_full=np.nan, peak_th_full=np.nan, n_windows=0,
                   null_peak_the=np.nan, frac_asc=np.nan)
    # length-matched near-ridge peak (final LM_STEPS; equal #windows across retained seeds)
    if n >= LM_STEPS:
        g = fthe[-LM_STEPS:]; out['peak_the_lm'] = float((g[WIN:] - g[:-WIN]).max())
    else:
        out['peak_the_lm'] = np.nan
    return out


def load_events():
    events = pd.read_csv(DATA_DIR / 'ca_z500_t700_events_1990-2025_detrended_mindur5.csv',
                         parse_dates=['start_date', 'end_date'])
    events = events[(events.threshold_sd == 1) & (events.variable == '500 hPa height (ridging)')].copy()
    events = events.sort_values('start_date').reset_index(drop=True)
    assert len(events) == 48, f'expected 48, got {len(events)}'
    events['label'] = events.start_date.dt.strftime('%Y%m%d')
    events['day5'] = events.start_date + pd.Timedelta(days=5)
    return events


def process_episode(ev):
    ds = xr.open_dataset(DATA_DIR / f'analog_trajectory_fields_{ev.label}.nc', engine='netcdf4')
    ds = ds.assign_coords(level=FETCH_LEVELS).sortby('level').sortby('latitude')
    lat_a = ds.latitude.values; lev_a = ds.level.values; lon_a = ds.longitude.values
    t0 = ds.time.values[0]; secs = (ds.time.values - t0) / np.timedelta64(1, 's')
    bnds = (lat_a.min(), lat_a.max(), lon_a.min(), lon_a.max(),
            lev_a.min(), lev_a.max(), secs.min(), secs.max())
    ip = {}
    for v in ['u', 'v', 'w']:
        a = ds[v].transpose('time', 'level', 'latitude', 'longitude').values.astype(np.float32, copy=False)
        ip[v] = RegularGridInterpolator((secs, lev_a, lat_a, lon_a), a, bounds_error=False, fill_value=None)
        ds = ds.drop_vars(v); del a; gc.collect()
    la = np.linspace(CA_LAT_S, CA_LAT_N, 5); lo = np.linspace(CA_LON_W, CA_LON_E, 5)
    ss = np.array([[b, a, 400.0] for a in la for b in lo])
    ts0 = (np.datetime64(ev.day5) - t0) / np.timedelta64(1, 's')
    H, A, T = integrate_ensemble(ss, ts0, ip, bnds, n_days=NDAYS, dt_minutes=DT_MIN)
    del ip['u'], ip['v']; gc.collect()
    grid = (secs, ds.level.values, ds.latitude.values, ds.longitude.values)
    for v in ['t', 'q']:
        a = ds[v].transpose('time', 'level', 'latitude', 'longitude').values.astype(np.float32, copy=False)
        ip[v] = RegularGridInterpolator(grid, a, bounds_error=False, fill_value=None)
        ds = ds.drop_vars(v); del a; gc.collect()
    ns1, nse, _ = H.shape; tg = np.repeat(T[:, None], nse, axis=1)
    LA, LAX, LO, LOX, PM, PX, TM, TX = bnds
    pts = np.column_stack([np.clip(tg.ravel(), TM, TX), np.clip(H[:, :, 2].ravel(), PM, PX),
                           np.clip(H[:, :, 1].ravel(), LA, LAX), np.clip(H[:, :, 0].ravel(), LO, LOX)])
    temp = ip['t'](pts).reshape(ns1, nse); q = ip['q'](pts).reshape(ns1, nse); wv = ip['w'](pts).reshape(ns1, nse)
    theta = temp * (1000.0 / H[:, :, 2]) ** KAPPA
    theta_e = theta * np.exp(LV * q / (CP_DRY * temp))
    rows = []
    for j in range(nse):
        act = A[:, j]; lvv = np.where(act)[0]; ei = lvv[-1] if len(lvv) else len(act) - 1
        fth = theta[ei::-1, j]; fthe = theta_e[ei::-1, j]; fw = wv[ei::-1, j]  # forward: origin->ridge
        if len(fth) < 2:
            continue
        r = seed_metrics(fth, fthe, fw); r.update(case=ev.label, seed=j); rows.append(r)
    del ds, ip, H, A, T, temp, q, wv, theta, theta_e; gc.collect()
    return rows


def process_2026():
    p = DATA_DIR / 'kinematic_entry_2026_paths.csv'
    if not p.exists():
        return []
    kp = pd.read_csv(p); rows = []
    for case, g0 in kp.groupby('case'):
        for j, gg in g0.groupby('seed'):
            gg = gg.sort_values('step')
            fth = gg.theta.values; fthe = gg.theta_e.values; fw = gg.w.values  # already forward
            if len(fth) < 2:
                continue
            r = seed_metrics(fth, fthe, fw); r.update(case=case, seed=int(j)); rows.append(r)
    return rows


def _iqr(s):
    return float(s.quantile(0.75) - s.quantile(0.25)) if len(s.dropna()) else np.nan


def aggregate(df):
    out = []
    for case, g in df.groupby('case'):
        ret = g[g.n_steps >= LM_STEPS]
        out.append(dict(
            case=case, n_seed=len(g), n_retained_lm=len(ret), median_days=g.days.median(),
            net_the_med=g.net_the.median(),
            peak_the_full_med=g.peak_the_full.median(), peak_the_full_iqr=_iqr(g.peak_the_full),
            peak_the_lm_med=ret.peak_the_lm.median() if len(ret) else np.nan,
            peak_the_lm_iqr=_iqr(ret.peak_the_lm),
            peak_th_full_med=g.peak_th_full.median(),
            null_peak_the_med=g.null_peak_the.median(),       # noise floor
            frac_seed_pos_peak=(g.peak_the_full > 0).mean(),
            # does the pulse clear the noise floor, per seed?
            frac_seed_peak_gt_null=((g.peak_the_full - g.null_peak_the) > 0).mean(),
        ))
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--limit', type=int, default=None)
    args = ap.parse_args()
    events = load_events()
    if args.limit:
        events = events.iloc[:args.limit]
        print(f'PILOT: {len(events)} episodes', flush=True)
    all_rows = []
    for _, ev in events.iterrows():
        all_rows += process_episode(ev)
        print(f'  [{ev.label}] done ({len(all_rows)} seed rows)', flush=True)
    all_rows += process_2026()
    df = pd.DataFrame(all_rows)
    sfx = '_pilot' if args.limit else ''
    per = OUT / f'peak24h_thetae_n48_perseed{sfx}.csv'; epi = OUT / f'peak24h_thetae_n48_episode{sfx}.csv'
    df.to_csv(per, index=False); ep = aggregate(df); ep.to_csv(epi, index=False)
    print(f'\nwrote {per.name} ({len(df)} rows), {epi.name} ({len(ep)} episodes)')

    # ---- validation gate: net_the per episode vs cached kinematic_entry_n48_split.csv ----
    cache = DATA_DIR / 'kinematic_entry_n48_split.csv'
    if cache.exists():
        kc = pd.read_csv(cache); kc['case'] = kc['case'].astype(str)
        cnet = kc.groupby('case').dthe.mean()
        mine = df[df.case.str.match(r'^\d{8}$')].groupby('case').net_the.mean()
        comp = pd.concat([cnet.rename('cache'), mine.rename('mine')], axis=1).dropna()
        if len(comp):
            comp['absdiff'] = (comp.cache - comp['mine']).abs()
            print(f'\nVALIDATION net_the vs kinematic_entry_n48_split.csv (n={len(comp)}): '
                  f'max|diff|={comp.absdiff.max():.2e} K  mean={comp.absdiff.mean():.2e}  (expect <1e-3)')
            if comp.absdiff.max() > 1e-2:
                print('  *** WARNING: validation > 1e-2 K -- integrator mismatch, do NOT trust peak metric')

    print('\n=== 2026 pair (seed-median; noise floor = null_peak_the) ===')
    for case in ['march_day5', 'latefeb_day5']:
        s = df[df.case == case]
        if len(s):
            print(f'  {case:14s} net_the={s.net_the.median():+5.2f}  '
                  f'peak_the_full={s.peak_the_full.median():+5.2f} (IQR {_iqr(s.peak_the_full):.2f})  '
                  f'peak_the_lm={s.peak_the_lm.median():+5.2f}  '
                  f'NULL={s.null_peak_the.median():+5.2f}  '
                  f'clears_null={(s.peak_the_full > s.null_peak_the).mean():.0%}')
    print('\nSeed-retention audit (n_retained_lm / n_seed):')
    print(ep[['case', 'n_seed', 'n_retained_lm', 'median_days']].to_string(index=False))


if __name__ == '__main__':
    main()
