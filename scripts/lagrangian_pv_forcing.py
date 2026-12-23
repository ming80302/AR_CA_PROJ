#!/usr/bin/env python3
"""
LAGRANGIAN version of the dynamical-forcing test: does the upper-level PV environment
the inflow parcels actually ASCEND THROUGH predict the ascent fraction / heating across
the 48 episodes?

This is the Lagrangian complement to:
  - dynamical_forcing_ascent.py  (fixed-box scalar, mostly null)
  - frac_asc_dynamical_composite.py (Eulerian composite, organized structure)

Non-circular by construction: we sample PV' (the forcing ENVIRONMENT), never omega or
divergence along the path (that would re-measure the ascent). A parcel that ascends
within / just ahead of an upper-level PV streamer (PV' > 0) is dynamically forced.

Method
------
Re-integrate the 48 episodes' 400-hPa ridge seeds back 10 days from analog_trajectory_
fields_<label>.nc (u,v,w, hourly, lat -5..65). Along each path, sample 300-hPa PV from
upstream_pv_theta_<year>.nc and convert to an anomaly PV' vs a ZONAL-MEAN day-of-year
climatology (removes the dominant PV(lat) gradient, isolating the streamer/eddy signal).
Per episode, average PV' over the parcels' IN-DOMAIN UPPER legs (p<=500 hPa, lat>=15 N --
the PV-file domain; the deep-tropical low-level legs have no PV data, an acknowledged
limitation: this sees the upper-level trough forcing, not the BL moisture leg).

Targets: frac_asc (kinematic_entry_n48_episode_means.csv), allseed heating
(population_trajectory_summary_n48.csv).

Outputs (research_review/):
  lagrangian_pv_forcing_n48.csv
  lagrangian_pv_forcing_n48.png
"""
import sys, warnings, gc
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from scipy.interpolate import RegularGridInterpolator
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
warnings.filterwarnings('ignore')

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / 'scripts'))
from eulerian_source_sst import load_targets_and_windows
DD = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
OUT = REPO / 'research_review'
FIT_YEARS = list(range(1990, 2026))
CA_LAT_S, CA_LAT_N, CA_LON_W, CA_LON_E = 32.0, 42.5, 235.0, 246.0
PV_LEVEL = 300.0


def zonal_pv_clim():
    """Zonal-mean 300 hPa PV climatology (dayofyear, lat) pooled 1990-2025, +/-5d smooth."""
    pieces = []
    for y in FIT_YEARS:
        f = DD / f'upstream_pv_theta_{y}.nc'
        if not f.exists():
            continue
        ds = xr.open_dataset(f, engine='netcdf4')
        zm = ds['pv'].sel(level=PV_LEVEL).mean('longitude')      # (time,lat)
        pieces.append(zm.load()); ds.close()
    allz = xr.concat(pieces, dim='time')
    clim = allz.groupby(allz['time'].dt.dayofyear).mean('time')  # (dayofyear,lat)
    clim = clim.pad(dayofyear=5, mode='wrap').rolling(dayofyear=11, center=True).mean().isel(
        dayofyear=slice(5, -5))
    return clim


# ---- minimal RK4 back-trajectory integrator (matches population notebook) ----
def integrate(seed_states, t_sec0, interp, bounds, n_days=10, dt_min=20):
    dt = -dt_min * 60.0
    nstep = int(n_days * 24 * 60 / dt_min)
    R = 6371000.0
    LATMIN, LATMAX, LONMIN, LONMAX, PMIN, PMAX, TMIN, TMAX = bounds
    states = seed_states.copy(); t = t_sec0
    hist = [states.copy()]; thist = [t]
    active = np.ones(len(states), bool)

    def vel(s, tt):
        tc = np.clip(tt, TMIN, TMAX)
        p = np.clip(s[:, 2], PMIN, PMAX); la = np.clip(s[:, 1], LATMIN, LATMAX); lo = np.clip(s[:, 0], LONMIN, LONMAX)
        pts = np.column_stack([np.full(len(s), tc), p, la, lo])
        u = interp['u'](pts); v = interp['v'](pts); w = interp['w'](pts)
        lar = np.deg2rad(s[:, 1])
        return np.column_stack([u / (R * np.cos(lar)) * (180 / np.pi), v / R * (180 / np.pi), w / 100.0])

    for _ in range(nstep):
        k1 = vel(states, t); k2 = vel(states + 0.5 * dt * k1, t + 0.5 * dt)
        k3 = vel(states + 0.5 * dt * k2, t + 0.5 * dt); k4 = vel(states + dt * k3, t + dt)
        nxt = states + (dt / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
        inb = ((nxt[:, 0] >= LONMIN) & (nxt[:, 0] <= LONMAX) & (nxt[:, 1] >= LATMIN) &
               (nxt[:, 1] <= LATMAX) & (nxt[:, 2] >= PMIN) & (nxt[:, 2] <= PMAX))
        states = np.where((active & inb)[:, None], nxt, states); active &= inb
        t += dt; hist.append(states.copy()); thist.append(t)
    return np.array(hist), np.array(thist)        # (nstep+1, nseed, 3), (nstep+1,)


def main():
    cases, targets, meta, window_for = load_targets_and_windows()
    em = pd.read_csv(OUT / 'kinematic_entry_n48_episode_means.csv', dtype={'case': str}).set_index('case')
    print('building zonal-mean PV climatology ...', flush=True)
    clim = zonal_pv_clim()
    clim_i = RegularGridInterpolator((clim.dayofyear.values, clim.latitude.values),
                                     clim.values, bounds_error=False, fill_value=None)  # (doy,lat) -> PV (SI)

    labels = [c for c in em.index if str(c)[:4].isdigit()]
    rows = []
    for i, label in enumerate(labels):
        year = int(str(label)[:4])
        ffield = DD / f'analog_trajectory_fields_{label}.nc'
        fpv = DD / f'upstream_pv_theta_{year}.nc'
        if not ffield.exists() or not fpv.exists():
            print('  skip', label, 'missing field/pv'); continue
        seed_time = pd.Timestamp(f'{str(label)[:4]}-{str(label)[4:6]}-{str(label)[6:8]}') + pd.Timedelta(days=5)

        ds = xr.open_dataset(ffield, engine='netcdf4')
        FETCH = [1000., 925., 850., 700., 600., 500., 400., 300., 250., 200., 150.]
        ds = ds.assign_coords(level=FETCH).sortby('level').sortby('latitude')
        lat = ds.latitude.values; lev = ds.level.values; lon = ds.longitude.values
        t0 = ds.time.values[0]; secs = (ds.time.values - t0) / np.timedelta64(1, 's')
        bounds = (lat.min(), lat.max(), lon.min(), lon.max(), lev.min(), lev.max(), secs.min(), secs.max())
        interp = {}
        for v in ['u', 'v', 'w']:
            arr = ds[v].transpose('time', 'level', 'latitude', 'longitude').values.astype(np.float32)
            interp[v] = RegularGridInterpolator((secs, lev, lat, lon), arr, bounds_error=False, fill_value=None)
            del arr
        lats = np.linspace(CA_LAT_S, CA_LAT_N, 5); lons = np.linspace(CA_LON_W, CA_LON_E, 5)
        seeds = np.array([[lo, la, 400.0] for la in lats for lo in lons])
        tsec0 = (np.datetime64(seed_time) - t0) / np.timedelta64(1, 's')
        hist, thist = integrate(seeds, tsec0, interp, bounds)
        times = t0 + (thist * 1e9).astype('timedelta64[ns]')
        ds.close(); del interp; gc.collect()

        # PV interpolator at 300 hPa over its domain (time, lat, lon)
        dpv = xr.open_dataset(fpv, engine='netcdf4').sortby('latitude')
        pv = dpv['pv'].sel(level=PV_LEVEL).transpose('time', 'latitude', 'longitude')
        pvsec = (dpv.time.values - t0) / np.timedelta64(1, 's')
        pv_i = RegularGridInterpolator((pvsec, pv.latitude.values, pv.longitude.values),
                                       pv.values.astype(np.float32), bounds_error=False, fill_value=np.nan)
        pv_latmin = float(pv.latitude.min())
        dpv.close()

        # sample PV' along each parcel's IN-DOMAIN upper leg (p<=500, lat>=pv_latmin)
        doy = pd.DatetimeIndex(times).dayofyear.values
        ep_pvp = []
        for j in range(hist.shape[1]):
            lo = hist[:, j, 0]; la = hist[:, j, 1]; p = hist[:, j, 2]
            m = (p <= 500.0) & (la >= pv_latmin)
            if m.sum() == 0:
                continue
            tt = (times[m] - t0) / np.timedelta64(1, 's')
            pvv = pv_i(np.column_stack([tt, la[m], lo[m]]))
            cl = clim_i(np.column_stack([np.clip(doy[m], 1, 365), la[m]]))   # zonal-mean clim (SI)
            pvp = (pvv - cl) * 1e6     # PVU anomaly
            ep_pvp.append(np.nanmean(pvp))
        pvp_mean = float(np.nanmean(ep_pvp)) if ep_pvp else np.nan
        rows.append(dict(case=str(label), pvprime_ascent=pvp_mean,
                         frac_asc=em.frac_asc.get(str(label), np.nan),
                         allseed=targets.allseed_mean.get(str(label), np.nan),
                         n_parcels_in_domain=len(ep_pvp)))
        print(f'  [{i+1}/{len(labels)}] {label}: PV\'={pvp_mean:+.3f} PVU  frac_asc={rows[-1]["frac_asc"]:.3f}  '
              f'({len(ep_pvp)}/25 parcels in PV domain)', flush=True)
        del pv_i; gc.collect()

    df = pd.DataFrame(rows).set_index('case')
    df.to_csv(OUT / 'lagrangian_pv_forcing_n48.csv')
    print('\n' + '=' * 70)
    m = df.dropna(subset=['pvprime_ascent', 'frac_asc'])
    r1, p1 = spearmanr(m.pvprime_ascent, m.frac_asc)
    m2 = df.dropna(subset=['pvprime_ascent', 'allseed'])
    r2, p2 = spearmanr(m2.pvprime_ascent, m2.allseed)
    print(f"Lagrangian PV' (ascent) -> frac_asc : rho={r1:+.3f} p={p1:.3f} (n={len(m)})")
    print(f"Lagrangian PV' (ascent) -> heating  : rho={r2:+.3f} p={p2:.3f} (n={len(m2)})")
    print(f'saved -> {OUT / "lagrangian_pv_forcing_n48.csv"}')

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
    for a, yc, yl, (r, p) in [(ax[0], 'frac_asc', 'kinematic ascent fraction frac_asc', (r1, p1)),
                              (ax[1], 'allseed', '400 hPa inflow heating Δθ (K)', (r2, p2))]:
        d = df.dropna(subset=['pvprime_ascent', yc])
        a.scatter(d.pvprime_ascent, d[yc], s=34, c='#4a6fa5', edgecolor='w', lw=0.4)
        a.axvline(0, color='0.8', lw=0.6); a.axhline(0, color='0.8', lw=0.6)
        a.set_xlabel("Lagrangian PV' encountered during ascent (PVU, zonal-anom)")
        a.set_ylabel(yl); a.set_title(f'ρ = {r:+.2f}, p = {p:.3f} (n={len(d)})', fontsize=10)
    fig.suptitle("Lagrangian upper-level PV forcing of the ascent (non-circular: PV environment, not ω), 48 episodes",
                 fontsize=11, y=1.02)
    fig.tight_layout(); fig.savefig(OUT / 'lagrangian_pv_forcing_n48.png', dpi=150, bbox_inches='tight')
    print(f'saved -> {OUT / "lagrangian_pv_forcing_n48.png"}')


if __name__ == '__main__':
    main()
