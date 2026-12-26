#!/usr/bin/env python3
"""Forward in-ridge RESIDENCE trajectories for March 2026 vs Late Feb 2026.

WHY (reviewer clause, flagged unsampled in rev1.txt/rev2.txt + memory
project_thetae_phase_decomposition): the existing back-trajectories are seeded at
the 400-hPa ridge at day5 and run BACKWARD, so they end at ridge ARRIVAL. The
phase the reviewer actually asked about -- "theta_e/MSE should decrease due to
radiative cooling [once the parcel is NOT ascending, i.e. sitting in the ridge]"
-- is the POST-ARRIVAL in-ridge residence, which is forward of day5 and never
sampled. This script integrates the SAME day5 ridge-box seeds FORWARD through the
residence and measures theta_e / MSE change on the NON-ascent (residence /
subsident) legs, which is the direct test of the radiative-cooling clause.

DATA: uses the EXISTING 2026 field file trajectory_fields_202602-202604.nc
(2026-02-20 -> 2026-04-02, hourly, u/v/w/t/q), so NO new fetch is needed. Forward
runway: March day5=2026-03-16 -> 2026-04-02 = 17 d; Late Feb day5=2026-02-25 ->
36 d. Both exceed RESID_DAYS.

METHOD (mirrors the project's established integrator so results are comparable):
  * Seeds: same 5x5 400-hPa CA ridge box (lat 32-42.5, lon 235-246) at each case's
    day5 (onset+5), identical to the backward ensemble -- these ARE the ridge-
    arrival parcels, now carried forward.
  * RK4, dt=20 min, FORWARD (dt>0). Verbatim integrator from
    peak_24h_thetae_n48.py / Section-10 of the phase-decomposition notebook, with
    the single change that the time step is positive.
  * theta = T (1000/p)^kappa ; theta_e = theta exp(Lv q / (cp_dry T))  [simplified,
    same as the notebook/peak_24h, no Bolton LCL -- keeps it comparable].
  * Literal MSE = cp_dry T + gz + Lv q, with gz from CUMULATIVE hydrostatic
    integration dgz = -R_dry * Tmean * dln(p) ALONG each parcel path (same
    construction as scripts/mse_origin_2026_decider.py; gz=0 referenced at
    arrival, so only CHANGES are interpreted).
  * Leg split by the parcel's OWN vertical motion: w_mid < ASCENT_W_THRESH =
    ascent; else RESIDENCE (quiescent/subsident). Same w convention / threshold as
    the kinematic entry split.

KEY OUTPUTS (what answers the reviewer):
  * dthe_resid_perday, dmse_resid_perday : mean theta_e / MSE change rate (K day^-1,
    kJ kg^-1 day^-1) accumulated over the RESIDENCE legs only. The clause predicts
    these are NEGATIVE (radiative cooling). This is the headline test.
  * dthe_asc_perday : same over ascent legs (expected ~0 / small for moist ascent).
  * frac_resid : fraction of in-domain residence time spent NOT ascending.
  * exit_day : when the seed leaves the field domain (east edge 250E etc); residence
    metrics use the in-domain portion only, and exit is reported, not hidden.

Outputs (research_review/):
  forward_inridge_residence_2026_perseed.csv
  forward_inridge_residence_2026_summary.csv
  forward_inridge_residence_2026.png
Usage:
  python forward_inridge_residence_2026.py --case march_day5 --resid-days 3   # pilot
  python forward_inridge_residence_2026.py                                    # both, full
"""
import argparse, gc
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from scipy.interpolate import RegularGridInterpolator

REPO = Path(__file__).resolve().parent.parent
DATA_DIR = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
FIELD_FILE = DATA_DIR / 'trajectory_fields_202602-202604.nc'
OUT = REPO / 'research_review'

R_EARTH = 6_371_000.0
R_DRY = 287.0
CP_DRY = 1004.0
LV = 2.501e6
KAPPA = 0.2854
G = 9.80665
FETCH_LEVELS = [1000.0, 925.0, 850.0, 700.0, 600.0, 500.0, 400.0, 300.0, 250.0, 200.0, 150.0]
# CA ridge seed box (same as peak_24h_thetae_n48.py) -- these are the ridge-arrival parcels
CA_LAT_S, CA_LAT_N = 32.0, 42.5
CA_LON_W, CA_LON_E = 235.0, 246.0
# subset box for forward residence (keeps memory modest; generous around the ridge + downstream
# to the field east edge). Parcels exiting are frozen and reported via exit_day.
SUB_LAT_S, SUB_LAT_N = 15.0, 62.0
SUB_LON_W, SUB_LON_E = 200.0, 250.0
DT_MIN = 20
RESID_DAYS = 10
ASCENT_W_THRESH = -0.05   # Pa/s; w_mid < thresh = ascent, else residence/subsidence

CASES = {  # label -> seed time (day5 = onset + 5), onset from get_jra3q_trajectory_fields.py SPECIAL
    'march_day5':   np.datetime64('2026-03-16T00'),   # onset 2026-03-11
    'latefeb_day5': np.datetime64('2026-02-25T00'),   # onset 2026-02-20
}


# ---------- integrator (verbatim from peak_24h_thetae_n48.py, direction-parametrized) ----------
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


def integrate_ensemble(seed_states, t_sec0, interp, bounds, n_days, dt_minutes, forward=True):
    dt = (1.0 if forward else -1.0) * dt_minutes * 60.0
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


# ---------- per-seed residence metrics on a FORWARD path (index 0 = ridge arrival) ----------
def seed_metrics(th, the, mse, w, p, lat, lon, nvalid):
    """th/the/mse/w/p/lat/lon are arrival->later; nvalid = # in-domain steps (incl. arrival)."""
    out = dict(n_valid=int(nvalid), days_valid=float((nvalid - 1) * DT_MIN / 60.0 / 24.0))
    if nvalid < 2:
        return {**out, **{k: np.nan for k in
                ('net_the', 'net_mse_kJ', 'dthe_resid_perday', 'dthe_asc_perday',
                 'dmse_resid_perday', 'dmse_asc_perday', 'frac_resid', 'exit_day',
                 'p_end', 'lat_end', 'lon_end')}}
    th, the, mse, w, p = th[:nvalid], the[:nvalid], mse[:nvalid], w[:nvalid], p[:nvalid]
    lat, lon = lat[:nvalid], lon[:nvalid]
    dt_day = DT_MIN / 60.0 / 24.0
    out['net_the'] = float(the[-1] - the[0])
    out['net_mse_kJ'] = float((mse[-1] - mse[0]) / 1000.0)
    out['p_end'] = float(p[-1]); out['lat_end'] = float(lat[-1]); out['lon_end'] = float(lon[-1])
    out['exit_day'] = float((nvalid - 1) * dt_day)  # time in-domain (full RESID_DAYS if never exits)
    wmid = 0.5 * (w[:-1] + w[1:])
    asc = wmid < ASCENT_W_THRESH             # per-step-pair ascent flag
    resid = ~asc
    dthe = np.diff(the); dmse = np.diff(mse)
    t_resid = resid.sum() * dt_day; t_asc = asc.sum() * dt_day
    out['frac_resid'] = float(resid.mean())
    # accumulated change over each leg type, normalized to per-day (the radiative-cooling test)
    out['dthe_resid_perday'] = float(dthe[resid].sum() / t_resid) if t_resid > 0 else np.nan
    out['dthe_asc_perday'] = float(dthe[asc].sum() / t_asc) if t_asc > 0 else np.nan
    out['dmse_resid_perday'] = float(dmse[resid].sum() / 1000.0 / t_resid) if t_resid > 0 else np.nan
    out['dmse_asc_perday'] = float(dmse[asc].sum() / 1000.0 / t_asc) if t_asc > 0 else np.nan
    return out


def process_case(label, seed_time, resid_days, field_file=FIELD_FILE,
                 sub_lon_e=SUB_LON_E):
    print(f'\n=== {label}  seed {str(seed_time)}  forward {resid_days} d  [{Path(field_file).name}] ===',
          flush=True)
    ds = xr.open_dataset(field_file, engine='netcdf4')
    # file stores `level` as integer index 0..10 in fetch order (index 0 = 1000 hPa);
    # remap to pressures UNCONDITIONALLY, same as peak_24h_thetae_n48.py line 165.
    ds = ds.assign_coords(level=FETCH_LEVELS)
    # subset: forward window [seed, seed+resid_days+buffer] and residence box
    t_end = seed_time + np.timedelta64(int(resid_days * 24) + 6, 'h')
    ds = ds.sortby('latitude')
    lat_asc = ds.latitude.values
    ds = ds.sel(time=slice(seed_time, t_end),
                latitude=slice(SUB_LAT_S, SUB_LAT_N),
                longitude=slice(SUB_LON_W, sub_lon_e)).sortby('level')
    ds.load()
    lat_a = ds.latitude.values; lev_a = ds.level.values; lon_a = ds.longitude.values
    t0 = ds.time.values[0]; secs = (ds.time.values - t0) / np.timedelta64(1, 's')
    print(f'  field subset: t {str(ds.time.values[0])[:13]}..{str(ds.time.values[-1])[:13]} '
          f'({len(secs)}h), lat {lat_a.min():.1f}-{lat_a.max():.1f}, lon {lon_a.min():.1f}-{lon_a.max():.1f}',
          flush=True)
    bnds = (lat_a.min(), lat_a.max(), lon_a.min(), lon_a.max(),
            lev_a.min(), lev_a.max(), secs.min(), secs.max())
    ip = {}
    for v in ['u', 'v', 'w']:
        a = ds[v].transpose('time', 'level', 'latitude', 'longitude').values.astype(np.float32, copy=False)
        ip[v] = RegularGridInterpolator((secs, lev_a, lat_a, lon_a), a, bounds_error=False, fill_value=None)
        del a; gc.collect()
    la = np.linspace(CA_LAT_S, CA_LAT_N, 5); lo = np.linspace(CA_LON_W, CA_LON_E, 5)
    ss = np.array([[b, a, 400.0] for a in la for b in lo])  # (lon, lat, p)
    ts0 = (seed_time - t0) / np.timedelta64(1, 's')
    H, A, T = integrate_ensemble(ss, float(ts0), ip, bnds, n_days=resid_days, dt_minutes=DT_MIN, forward=True)
    del ip['u'], ip['v']; gc.collect()
    grid = (secs, lev_a, lat_a, lon_a)
    for v in ['t', 'q']:
        a = ds[v].transpose('time', 'level', 'latitude', 'longitude').values.astype(np.float32, copy=False)
        ip[v] = RegularGridInterpolator(grid, a, bounds_error=False, fill_value=None)
        del a; gc.collect()
    ns1, nse, _ = H.shape; tg = np.repeat(T[:, None], nse, axis=1)
    LA, LAX, LO, LOX, PM, PX, TM, TX = bnds
    pts = np.column_stack([np.clip(tg.ravel(), TM, TX), np.clip(H[:, :, 2].ravel(), PM, PX),
                           np.clip(H[:, :, 1].ravel(), LA, LAX), np.clip(H[:, :, 0].ravel(), LO, LOX)])
    temp = ip['t'](pts).reshape(ns1, nse); q = ip['q'](pts).reshape(ns1, nse); wv = ip['w'](pts).reshape(ns1, nse)
    pp = H[:, :, 2]
    theta = temp * (1000.0 / pp) ** KAPPA
    theta_e = theta * np.exp(LV * q / (CP_DRY * temp))
    # gz from cumulative hydrostatic integration along each path: dgz = -R T_mean dln p
    lnp = np.log(pp)
    Tmean = 0.5 * (temp[:-1] + temp[1:])
    dgz = -R_DRY * Tmean * np.diff(lnp, axis=0)
    gz = np.vstack([np.zeros((1, nse)), np.cumsum(dgz, axis=0)])  # gz=0 at arrival
    mse = CP_DRY * temp + gz + LV * q
    rows = []
    for j in range(nse):
        act = A[:, j]
        nv = int(np.argmin(act)) if (not act.all()) else len(act)  # first False = exit; else all valid
        if act.all():
            nv = len(act)
        r = seed_metrics(theta[:, j], theta_e[:, j], mse[:, j], wv[:, j],
                         pp[:, j], H[:, j, 1], H[:, j, 0], nv)
        r.update(case=label, seed=j); rows.append(r)
    # seed-median forward series (in-domain only) for the figure
    tdays = np.arange(ns1) * DT_MIN / 60.0 / 24.0
    masked_the = np.where(A, theta_e, np.nan)
    masked_mse = np.where(A, mse / 1000.0, np.nan)
    series = pd.DataFrame({'case': label, 'day': tdays,
                           'theta_e_med': np.nanmedian(masked_the, axis=1),
                           'mse_kJ_med': np.nanmedian(masked_mse, axis=1),
                           'n_active': A.sum(axis=1)})
    del ds, ip, H, A, T, temp, q, wv, theta, theta_e, mse, gz; gc.collect()
    return rows, series


def summarize(df):
    out = []
    for case, g in df.groupby('case'):
        out.append(dict(
            case=case, n_seed=len(g),
            median_days_valid=g.days_valid.median(),
            frac_resid_med=g.frac_resid.median(),
            net_the_med=g.net_the.median(),
            net_mse_kJ_med=g.net_mse_kJ.median(),
            dthe_resid_perday_med=g.dthe_resid_perday.median(),
            dthe_asc_perday_med=g.dthe_asc_perday.median(),
            dmse_resid_perday_med=g.dmse_resid_perday.median(),
            dmse_asc_perday_med=g.dmse_asc_perday.median(),
            frac_seed_resid_cooling=(g.dthe_resid_perday < 0).mean(),
            exit_day_med=g.exit_day.median(),
        ))
    return pd.DataFrame(out)


def make_figure(series, summ, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    colors = {'march_day5': '#c0392b', 'latefeb_day5': '#2c3e50'}
    names = {'march_day5': 'March 2026', 'latefeb_day5': 'Late Feb 2026'}
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))
    for case, s in series.groupby('case'):
        c = colors.get(case, 'k'); nm = names.get(case, case)
        s = s.sort_values('day')
        keep = s.n_active >= 3  # drop tail where <3 seeds remain in-domain
        axes[0].plot(s.day[keep], s.theta_e_med[keep] - s.theta_e_med.iloc[0], color=c, lw=2, label=nm)
        axes[1].plot(s.day[keep], s.mse_kJ_med[keep] - s.mse_kJ_med.iloc[0], color=c, lw=2, label=nm)
    for ax, ttl, yl in [(axes[0], r'In-ridge $\theta_e$ evolution', r'$\Delta\theta_e$ since arrival (K)'),
                        (axes[1], 'In-ridge MSE evolution', r'$\Delta$MSE since arrival (kJ kg$^{-1}$)')]:
        ax.axhline(0, color='0.6', lw=0.8); ax.set_xlabel('days after ridge arrival (day5)')
        ax.set_ylabel(yl); ax.set_title(ttl); ax.legend(frameon=False, fontsize=9)
    # residence-leg cooling-rate bars (the reviewer test)
    x = np.arange(len(summ)); w = 0.35
    axes[2].bar(x - w/2, summ.dthe_resid_perday_med, w, color='#7f8c8d', label='residence legs')
    axes[2].bar(x + w/2, summ.dthe_asc_perday_med, w, color='#2980b9', label='ascent legs')
    axes[2].axhline(0, color='k', lw=0.8)
    axes[2].set_xticks(x); axes[2].set_xticklabels([names.get(c, c) for c in summ.case], fontsize=9)
    axes[2].set_ylabel(r'$\theta_e$ change rate (K day$^{-1}$)')
    axes[2].set_title(r'$\theta_e$ tendency by leg (residence = radiative test)')
    axes[2].legend(frameon=False, fontsize=9)
    fig.suptitle('Forward in-ridge RESIDENCE trajectories (post-arrival, 2026 pair) — '
                 'tests the radiative-cooling clause unsampled by back-trajectories', fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(path, dpi=130, bbox_inches='tight')
    print(f'  wrote {path.name}')


def load_hist_events():
    """48 historical ridging episodes, same catalog/order as get_forward_residence_fields.py."""
    ev = pd.read_csv(DATA_DIR / 'ca_z500_t700_events_1990-2025_detrended_mindur5.csv',
                     parse_dates=['start_date', 'end_date'])
    ev = ev[(ev.threshold_sd == 1) & (ev.variable == '500 hPa height (ridging)')].copy()
    ev = ev.sort_values('start_date').reset_index(drop=True)
    ev['label'] = ev.start_date.dt.strftime('%Y%m%d')
    ev['day5'] = ev.start_date + pd.Timedelta(days=5)
    return ev


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', choices=list(CASES), default=None, help='one 2026 case (pilot); default both')
    ap.add_argument('--historical', action='store_true',
                    help='run the n=48 population from forward_residence_fields_<label>.nc (needs the fetch)')
    ap.add_argument('--resid-days', type=float, default=RESID_DAYS)
    args = ap.parse_args()

    if args.historical:
        ev = load_hist_events()
        all_rows = []
        missing = []
        for _, e in ev.iterrows():
            ff = DATA_DIR / f'forward_residence_fields_{e.label}.nc'
            if not ff.exists():
                missing.append(e.label); continue
            rows, _ = process_case(e.label, np.datetime64(e.day5), args.resid_days,
                                   field_file=ff, sub_lon_e=300.0)
            all_rows += rows
        df = pd.DataFrame(all_rows)
        summ = summarize(df)
        per = OUT / 'forward_inridge_residence_n48_perseed.csv'
        smr = OUT / 'forward_inridge_residence_n48_summary.csv'
        df.to_csv(per, index=False); summ.to_csv(smr, index=False)
        print(f'\nwrote {per.name} ({len(df)} seed rows, {df.case.nunique()} episodes), {smr.name}')
        if missing:
            print(f'MISSING fields for {len(missing)} episodes (fetch incomplete): {missing}')
        cols = ['case', 'median_days_valid', 'frac_resid_med', 'exit_day_med',
                'dthe_resid_perday_med', 'dthe_asc_perday_med', 'net_the_med',
                'frac_seed_resid_cooling']
        print('\n=== n=48 SUMMARY (seed-median per episode) ===')
        print(summ[cols].to_string(index=False))
        # population-level: fraction of episodes whose residence cools in theta_e
        rc = summ.dthe_resid_perday_med
        print(f'\nPOPULATION: {(rc < 0).sum()}/{len(summ)} episodes have NEGATIVE residence dthe '
              f'(median {rc.median():+.2f} K/day); residence frac median {summ.frac_resid_med.median():.2f}')
        return

    cases = [args.case] if args.case else list(CASES)
    all_rows, all_series = [], []
    for c in cases:
        rows, series = process_case(c, CASES[c], args.resid_days)
        all_rows += rows; all_series.append(series)
    df = pd.DataFrame(all_rows)
    series = pd.concat(all_series, ignore_index=True)
    summ = summarize(df)
    sfx = f'_{args.case}' if args.case else ''
    per = OUT / f'forward_inridge_residence_2026_perseed{sfx}.csv'
    smr = OUT / f'forward_inridge_residence_2026_summary{sfx}.csv'
    df.to_csv(per, index=False); summ.to_csv(smr, index=False)
    print(f'\nwrote {per.name} ({len(df)} seed rows), {smr.name}')
    print('\n=== SUMMARY (seed-median) ===')
    cols = ['case', 'median_days_valid', 'frac_resid_med', 'exit_day_med',
            'dthe_resid_perday_med', 'dthe_asc_perday_med', 'dmse_resid_perday_med',
            'net_the_med', 'frac_seed_resid_cooling']
    print(summ[cols].to_string(index=False))
    if not args.case:
        make_figure(series, summ, OUT / 'forward_inridge_residence_2026.png')


if __name__ == '__main__':
    main()
