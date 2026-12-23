#!/usr/bin/env python3
"""
FORCING-SIDE Lagrangian PV metric: sample 300-hPa PV' UPSTREAM (west / west+poleward)
of each parcel during its ascent -- the trough position that would FORCE the lifting --
rather than at the parcel (which, in lagrangian_pv_forcing.py, measured the low-PV
outflow ridge the ascent builds: PV'<0, a consequence, not forcing).

A parcel lifted ahead of an upstream trough should see POSITIVE PV' to its WEST. If
high-frac_asc / high-heating episodes have larger upstream PV', that is positive,
non-circular evidence of trough forcing (the forcing is displaced from the parcel, as
the Fig.7 composite shows the PV streamer sitting NW of the ascent).

Tests several offsets in ONE re-integration pass (at-parcel baseline + 10 deg W, 15 deg W,
and 12 deg W + 6 deg poleward). PV' = PV minus zonal-mean day-of-year climatology at the
OFFSET latitude. Sampled over each parcel's in-domain upper ascent (p<=500, offset point
inside the PV domain). Per-episode mean over parcels; correlate vs frac_asc and heating.

Output: research_review/lagrangian_pv_forcing_upstream_n48.{csv,png}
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
from lagrangian_pv_forcing import integrate, zonal_pv_clim, CA_LAT_S, CA_LAT_N, CA_LON_W, CA_LON_E, PV_LEVEL
DD = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
OUT = REPO / 'research_review'

# (name, dlon, dlat): where to sample PV relative to the parcel. West = upstream.
OFFSETS = [('at', 0.0, 0.0), ('w10', -10.0, 0.0), ('w15', -15.0, 0.0), ('nw', -12.0, 6.0)]


def main():
    cases, targets, meta, window_for = load_targets_and_windows()
    em = pd.read_csv(OUT / 'kinematic_entry_n48_episode_means.csv', dtype={'case': str}).set_index('case')
    print('building zonal-mean PV climatology ...', flush=True)
    clim = zonal_pv_clim()
    clim_i = RegularGridInterpolator((clim.dayofyear.values, clim.latitude.values),
                                     clim.values, bounds_error=False, fill_value=None)

    labels = [c for c in em.index if str(c)[:4].isdigit()]
    rows = []
    for i, label in enumerate(labels):
        year = int(str(label)[:4])
        ffield = DD / f'analog_trajectory_fields_{label}.nc'; fpv = DD / f'upstream_pv_theta_{year}.nc'
        if not ffield.exists() or not fpv.exists():
            print('  skip', label); continue
        seed_time = pd.Timestamp(f'{str(label)[:4]}-{str(label)[4:6]}-{str(label)[6:8]}') + pd.Timedelta(days=5)
        ds = xr.open_dataset(ffield, engine='netcdf4')
        FETCH = [1000., 925., 850., 700., 600., 500., 400., 300., 250., 200., 150.]
        ds = ds.assign_coords(level=FETCH).sortby('level').sortby('latitude')
        lat = ds.latitude.values; lev = ds.level.values; lon = ds.longitude.values
        t0 = ds.time.values[0]; secs = (ds.time.values - t0) / np.timedelta64(1, 's')
        bounds = (lat.min(), lat.max(), lon.min(), lon.max(), lev.min(), lev.max(), secs.min(), secs.max())
        interp = {}
        for v in ['u', 'v', 'w']:
            interp[v] = RegularGridInterpolator((secs, lev, lat, lon),
                ds[v].transpose('time', 'level', 'latitude', 'longitude').values.astype(np.float32),
                bounds_error=False, fill_value=None)
        lats = np.linspace(CA_LAT_S, CA_LAT_N, 5); lons = np.linspace(CA_LON_W, CA_LON_E, 5)
        seeds = np.array([[lo, la, 400.0] for la in lats for lo in lons])
        tsec0 = (np.datetime64(seed_time) - t0) / np.timedelta64(1, 's')
        hist, thist = integrate(seeds, tsec0, interp, bounds)
        times = t0 + (thist * 1e9).astype('timedelta64[ns]')
        doy = pd.DatetimeIndex(times).dayofyear.values
        ds.close(); del interp; gc.collect()

        dpv = xr.open_dataset(fpv, engine='netcdf4').sortby('latitude')
        pv = dpv['pv'].sel(level=PV_LEVEL).transpose('time', 'latitude', 'longitude')
        pvsec = (dpv.time.values - t0) / np.timedelta64(1, 's')
        pv_i = RegularGridInterpolator((pvsec, pv.latitude.values, pv.longitude.values),
                                       pv.values.astype(np.float32), bounds_error=False, fill_value=np.nan)
        pv_latmin, pv_latmax = float(pv.latitude.min()), float(pv.latitude.max())
        pv_lonmin, pv_lonmax = float(pv.longitude.min()), float(pv.longitude.max())
        dpv.close()

        ep = {nm: [] for nm, _, _ in OFFSETS}
        for j in range(hist.shape[1]):
            lo = hist[:, j, 0]; la = hist[:, j, 1]; p = hist[:, j, 2]
            asc = p <= 500.0                                   # upper ascent leg
            if asc.sum() == 0:
                continue
            tt = (times[asc] - t0) / np.timedelta64(1, 's')
            for nm, dlon, dlat in OFFSETS:
                slat = la[asc] + dlat; slon = lo[asc] + dlon
                ok = (slat >= pv_latmin) & (slat <= pv_latmax) & (slon >= pv_lonmin) & (slon <= pv_lonmax)
                if ok.sum() == 0:
                    continue
                pvv = pv_i(np.column_stack([tt[ok], slat[ok], slon[ok]]))
                cl = clim_i(np.column_stack([np.clip(doy[asc][ok], 1, 365), slat[ok]]))
                ep[nm].append(np.nanmean((pvv - cl) * 1e6))
        r = dict(case=str(label), frac_asc=em.frac_asc.get(str(label), np.nan),
                 allseed=targets.allseed_mean.get(str(label), np.nan))
        for nm, _, _ in OFFSETS:
            r[f'pvp_{nm}'] = float(np.nanmean(ep[nm])) if ep[nm] else np.nan
        rows.append(r)
        print(f'  [{i+1}/{len(labels)}] {label}: at={r["pvp_at"]:+.2f} w10={r["pvp_w10"]:+.2f} '
              f'w15={r["pvp_w15"]:+.2f} nw={r["pvp_nw"]:+.2f} PVU  frac_asc={r["frac_asc"]:.3f}', flush=True)
        del pv_i; gc.collect()

    df = pd.DataFrame(rows).set_index('case')
    df.to_csv(OUT / 'lagrangian_pv_forcing_upstream_n48.csv')
    print('\n' + '=' * 72)
    print(f'{"offset":>6s}  {"-> frac_asc":>20s}   {"-> heating":>20s}   mean PV\'')
    res = {}
    for nm, _, _ in OFFSETS:
        m1 = df.dropna(subset=[f'pvp_{nm}', 'frac_asc']); r1, p1 = spearmanr(m1[f'pvp_{nm}'], m1.frac_asc)
        m2 = df.dropna(subset=[f'pvp_{nm}', 'allseed']); r2, p2 = spearmanr(m2[f'pvp_{nm}'], m2.allseed)
        res[nm] = (r1, p1, r2, p2)
        print(f'{nm:>6s}  rho={r1:+.3f} p={p1:.3f}      rho={r2:+.3f} p={p2:.3f}      {df[f"pvp_{nm}"].mean():+.3f}')
    print(f'saved -> {OUT / "lagrangian_pv_forcing_upstream_n48.csv"}')

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
    nm = 'w15'  # the upstream-forcing panel
    for a, yc, yl in [(ax[0], 'frac_asc', 'kinematic ascent fraction frac_asc'),
                      (ax[1], 'allseed', '400 hPa inflow heating Δθ (K)')]:
        m = df.dropna(subset=[f'pvp_{nm}', yc]); r, p = spearmanr(m[f'pvp_{nm}'], m[yc])
        a.scatter(m[f'pvp_{nm}'], m[yc], s=34, c='#8c4a6f', edgecolor='w', lw=0.4)
        a.axvline(0, color='0.8', lw=0.6); a.axhline(0, color='0.8', lw=0.6)
        a.set_xlabel("upstream (15°W of parcel) PV' during ascent (PVU, zonal-anom)")
        a.set_ylabel(yl); a.set_title(f'ρ = {r:+.2f}, p = {p:.3f} (n={len(m)})', fontsize=10)
    fig.suptitle("Forcing-side Lagrangian PV': PV sampled UPSTREAM (15°W) of each ascending parcel "
                 "(positive PV' = trough to the west forcing the lift)", fontsize=10.5, y=1.02)
    fig.tight_layout(); fig.savefig(OUT / 'lagrangian_pv_forcing_upstream_n48.png', dpi=150, bbox_inches='tight')
    print(f'saved -> {OUT / "lagrangian_pv_forcing_upstream_n48.png"}')


if __name__ == '__main__':
    main()
