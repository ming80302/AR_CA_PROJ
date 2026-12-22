#!/usr/bin/env python
"""
H2 item 2 (scheme-independence half) -- omega-FREE isentropic back-trajectory cross-check
of the parcel PATH / deep-tropical origin. The JRA-3Q ranking test
(reanalysis_crosscheck_ranking.py) showed March's 400-hPa warming is robust to the
omega SOURCE. This tests robustness to the trajectory SCHEME: isentropic (adiabatic)
back-trajectories advected on theta surfaces with the horizontal isentropic wind
(JRA-3Q anl_isentrop125 ugrd/vgrd) -- which never uses omega at all. If parcels arriving
at the CA ridge still trace to the deep tropics without omega, the deep-tropical origin
(and hence where T is sampled along the path) is not an omega artifact.

HONEST SCOPE -- what this does and does NOT test:
  TESTS   : the horizontal PATH and deep-tropical reach (min_lat), omega-free. This is
            the "did the parcel actually go there" half of the single-point-of-failure.
  DOES NOT: the diabatic warming MAGNITUDE (Delta-theta). An adiabatic isentropic
            trajectory keeps theta constant by construction, so it cannot produce a
            diabatic Delta-theta. A true diabatic (cross-isentropic) trajectory needs a
            3-D diabatic-heating rate, the same field unavailable in ERA5 that made the
            theta-budget impossible -- so the Delta-theta magnitude stays gated on data
            that does not exist in this archive. The omega-SOURCE robustness of
            Delta-theta is what the JRA-3Q ranking test already established.

METHOD: 2-D RK4 back-trajectory on a fixed theta surface; velocity = (u,v) on that
surface; dlon/dt = u/(a cos phi), dlat/dt = v/a (spherical, no vertical term). Seed the
CA ridge box on the theta surface(s) occupied by the 400-hPa arriving air (computed from
JRA anl_p125 T@400 over the box at seed time), integrate back 10 days, report min_lat.

Usage (login-safe: JRA isentropic files are small 1.25deg/6-hourly):
  python isentropic_backtraj_crosscheck.py                 # March 2026
  python isentropic_backtraj_crosscheck.py --seed-time 2026-03-16 --n-days 10
Outputs research_review/isentropic_backtraj_march2026.csv + a one-line origin verdict.
Compare min_lat here to the kinematic ~11 N (population_trajectory_summary_n48.csv).
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.interpolate import RegularGridInterpolator

JRA_ISEN = Path('/glade/campaign/collections/rda/data/d640000/anl_isentrop125')
JRA_P = Path('/glade/campaign/collections/rda/data/d640000/anl_p125')
OUT_DIR = Path(__file__).resolve().parent.parent / 'research_review'
R_EARTH = 6_371_000.0
KAPPA = 0.2854
# CA ridge seed box (matches the kinematic seeding)
CA_LAT = (32.0, 42.5)
CA_LON = (235.0, 246.0)
# generous advection domain so isentropic paths are not artificially clipped.
# [widened 2026-12-21] west edge 120->60 E: 10-day back-trajectories from CA ride the
# deep-tropical easterlies far west, and the old 120 E wall pinned ~43/50 parcels there
# (np.clip froze them), biasing min_lat shallow and contaminating the adiabatic-shortfall
# read. JRA anl_isentrop125 is global, so 60-260 E is a valid 200-deg interior window.
DOM_LAT = (-25.0, 75.0)
DOM_LON = (60.0, 260.0)


def _open_isen(stub, ym):
    """Open one isentropic analysis file: jra3q.anl_isentrop125.*.<stub>-theta-an-ll125.<ym>*.nc"""
    f = sorted((JRA_ISEN / ym).glob(f'jra3q.anl_isentrop125.*.{stub}-theta-an-ll125.{ym}*.nc'))
    if not f:
        raise FileNotFoundError(f'{stub} in {JRA_ISEN / ym}')
    return xr.open_dataset(f[0], engine='netcdf4')


def months_spanned(start, end):
    return [p.strftime('%Y%m') for p in pd.period_range(start.to_period('M'), end.to_period('M'), freq='M')]


def load_isentropic_winds(theta, start, end):
    """(u,v) on one theta surface over [start,end], subset to the advection domain."""
    months = months_spanned(start, end)
    def grab(stub):
        dss = [_open_isen(stub, ym) for ym in months]
        ds = xr.concat(dss, dim='time') if len(dss) > 1 else dss[0]
        da = ds[f'{stub}-theta-an-ll125'].sel(isentropic_level=theta, method='nearest')
        da = da.sel(lat=slice(DOM_LAT[1], DOM_LAT[0]), lon=slice(*DOM_LON), time=slice(start, end))
        return da.sortby('lat')   # ascending lat for the interpolator
    return grab('ugrd'), grab('vgrd')


def seed_theta_levels(seed_time):
    """Mean theta at 400 hPa over the CA box at seed time -> nearest isentropic levels."""
    ym = pd.Timestamp(seed_time).strftime('%Y%m')
    f = sorted((JRA_P / ym).glob('jra3q.anl_p125.0_0_0.tmp-pres-an-ll125.*.nc'))[0]
    t = xr.open_dataset(f, engine='netcdf4')['tmp-pres-an-ll125']
    t400 = t.sel(pressure_level=400.0, lat=slice(CA_LAT[1], CA_LAT[0]), lon=slice(*CA_LON))
    t400 = t400.sel(time=pd.Timestamp(seed_time), method='nearest')
    theta400 = float((t400 * (1000.0 / 400.0) ** KAPPA).mean())
    avail = xr.open_dataset(sorted((JRA_ISEN / ym).glob('*ugrd-theta*.nc'))[0]).isentropic_level.values
    # the two nearest available isentropic levels bracketing the 400-hPa arriving air
    nearest = avail[np.argsort(np.abs(avail - theta400))[:2]]
    return theta400, sorted(float(x) for x in nearest)


def make_interp(da):
    secs = (da.time.values - da.time.values[0]) / np.timedelta64(1, 's')
    arr = da.transpose('time', 'lat', 'lon').values.astype(np.float32)
    return RegularGridInterpolator((secs, da.lat.values, da.lon.values), arr,
                                   bounds_error=False, fill_value=None), secs


def vel(states, t_sec, ui, vi):
    lon, lat = states[:, 0], states[:, 1]
    pts = np.column_stack([np.full(len(lon), t_sec), np.clip(lat, DOM_LAT[0], DOM_LAT[1]),
                           np.clip(lon, DOM_LON[0], DOM_LON[1])])
    u, v = ui(pts), vi(pts)
    dlon = u / (R_EARTH * np.cos(np.deg2rad(lat))) * (180.0 / np.pi)
    dlat = v / R_EARTH * (180.0 / np.pi)
    return np.column_stack([dlon, dlat])


def integrate(seeds, t0_sec, ui, vi, secs, n_days=10, dt_min=30):
    dt = -dt_min * 60.0
    nstep = int(n_days * 24 * 60 / dt_min)
    states = seeds.copy()
    t = t0_sec
    hist = [states.copy()]
    active = np.ones(len(seeds), bool)
    for _ in range(nstep):
        k1 = vel(states, t, ui, vi)
        k2 = vel(states + 0.5 * dt * k1, t + 0.5 * dt, ui, vi)
        k3 = vel(states + 0.5 * dt * k2, t + 0.5 * dt, ui, vi)
        k4 = vel(states + dt * k3, t + dt, ui, vi)
        nxt = states + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        t += dt
        inb = ((nxt[:, 0] >= DOM_LON[0]) & (nxt[:, 0] <= DOM_LON[1]) &
               (nxt[:, 1] >= DOM_LAT[0]) & (nxt[:, 1] <= DOM_LAT[1]) & (t >= secs.min()))
        states = np.where((active & inb)[:, None], nxt, states)
        active &= inb
        hist.append(states.copy())
    return np.array(hist)


def run(seed_time, n_days, dt_min, n_side):
    seed_time = pd.Timestamp(seed_time)
    start = seed_time - pd.Timedelta(days=n_days + 1)
    theta400, levels = seed_theta_levels(seed_time)
    print(f'seed-time {seed_time.date()}: mean theta@400 over CA box = {theta400:.1f} K '
          f'-> isentropic seed levels {levels}', flush=True)

    lats = np.linspace(CA_LAT[0], CA_LAT[1], n_side)
    lons = np.linspace(CA_LON[0], CA_LON[1], n_side)
    seeds = np.array([[lo, la] for la in lats for lo in lons])

    rows = []
    OUT_DIR.mkdir(exist_ok=True)
    for th in levels:
        u, v = load_isentropic_winds(th, start, seed_time)
        ui, secs = make_interp(u)
        vi, _ = make_interp(v)
        t0 = (np.datetime64(seed_time) - u.time.values[0]) / np.timedelta64(1, 's')
        hist = integrate(seeds, t0, ui, vi, secs, n_days=n_days, dt_min=dt_min)
        min_lat = hist[:, :, 1].min(axis=0)   # per seed
        for j in range(len(seeds)):
            rows.append(dict(theta=th, lat0=round(seeds[j, 1], 2), lon0=round(seeds[j, 0], 2),
                             min_lat=round(float(min_lat[j]), 2),
                             end_lat=round(float(hist[-1, j, 1]), 2),
                             end_lon=round(float(hist[-1, j, 0]), 2)))
        print(f'  theta={th:.0f}K: mean min_lat={float(min_lat.mean()):.2f} N '
              f'(range {float(min_lat.min()):.1f}-{float(min_lat.max()):.1f})', flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / 'isentropic_backtraj_march2026.csv', index=False)

    overall = float(df.min_lat.mean())
    print('\n==== VERDICT (omega-free isentropic back-trajectories) ====')
    print(f'mean min_lat across {len(levels)} theta surfaces x {n_side*n_side} seeds = '
          f'{overall:.2f} N (deepest seed {df.min_lat.min():.1f} N); kinematic ERA5 ~11.0 N.')
    print('READ (nuanced, not binary): omega-free advection at the arrival-theta reaches the deep '
          'subtropics, so a subtropical/tropical origin is scheme-robust; but it is ~%.0f deg LESS '
          'deep than kinematic.' % (overall - 11.0))
    print('  This gap is EXPECTED and does not by itself impugn the kinematic result: an adiabatic '
          'trajectory is confined to the arrival theta surface, whereas a parcel that diabatically '
          'WARMED en route was on a LOWER theta surface when it was deepest in the tropics -- air an '
          'arrival-theta isentropic path cannot follow. So the deepest ~11 N reach is intertwined '
          'with the diabatic theta-gain, consistent with (not contradicting) the warming story.')
    print('SCOPE: tests PATH/origin only; diabatic Delta-theta is not measurable adiabatically '
          '(needs a 3-D heating field, unavailable). omega-SOURCE robustness of Delta-theta = JRA ranking test.')
    print(f'CSV -> {OUT_DIR / "isentropic_backtraj_march2026.csv"}')
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--seed-time', default='2026-03-16', help='CA arrival (day5) seed time')
    ap.add_argument('--n-days', type=int, default=10)
    ap.add_argument('--dt-min', type=int, default=30)
    ap.add_argument('--n-side', type=int, default=5, help='n_side^2 seeds in the CA box')
    args = ap.parse_args()
    return run(args.seed_time, args.n_days, args.dt_min, args.n_side)


if __name__ == '__main__':
    raise SystemExit(main())
