#!/usr/bin/env python3
"""
Composite upstream dynamical structure for HIGH vs LOW kinematic-ascent-fraction
episodes -- the non-circular positive test of "dynamically-forced ascent".

Rather than correlating a fixed-box scalar (dynamical_forcing_ascent.py, mostly null),
this composites the full upstream anomaly FIELDS over each episode window and contrasts
the high-frac_asc tercile (n=16) against the low tercile (n=17). If high-ascent episodes
sit under a systematically deeper / more-equatorward upstream trough + PV streamer +
stronger jet, that is spatial evidence the circulation forces the ascent -- the H2
trough-ridge mechanism. Non-circular: we composite the FORCING fields (Z300/jet/PV),
never omega or divergence sampled along the parcel path.

Fields (episode-window mean anomaly vs 1990-2025 day-of-year climatology, +/-5d pooled):
  z300  (upstream_pacific_<y>.nc) : trough/ridge
  u300  (upstream_pacific_<y>.nc) : jet
  pv300 (upstream_pv_theta_<y>.nc, level=300) : PV trough / streamer

Group = frac_asc terciles from kinematic_entry_n48_episode_means.csv.
Significance: per-gridpoint Welch t-test, high vs low; stipple p<0.10.

Outputs (research_review/):
  frac_asc_dynamical_composite.png
  frac_asc_dynamical_composite_meta.csv
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import ttest_ind
warnings.filterwarnings('ignore')

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / 'scripts'))
from eulerian_source_sst import load_targets_and_windows

DD = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
OUT = REPO / 'research_review'
FIT_YEARS = list(range(1990, 2026)); CLIM_WIN = 5


def doy_clim(field_by_year):
    """Pooled +/-5-day day-of-year climatology map from {year: DataArray(time,lat,lon)}."""
    allda = xr.concat([field_by_year[y] for y in FIT_YEARS if y in field_by_year], dim='time')
    doy = allda['time'].dt.dayofyear
    clim = allda.groupby(doy).mean('time')                      # (dayofyear,lat,lon)
    # +/-5d circular smoothing
    sm = clim.pad(dayofyear=CLIM_WIN, mode='wrap').rolling(dayofyear=2 * CLIM_WIN + 1, center=True).mean().isel(
        dayofyear=slice(CLIM_WIN, -CLIM_WIN))
    return sm


def load_field(varname, source):
    """Return {year: DataArray(time,lat,lon)} for a single 2D field across years."""
    by_year = {}
    for y in FIT_YEARS + [2026]:
        f = DD / (f'upstream_pacific_{y}.nc' if source == 'up' else f'upstream_pv_theta_{y}.nc')
        if not f.exists():
            continue
        ds = xr.open_dataset(f, engine='netcdf4')
        da = ds[varname]
        if 'level' in da.dims:
            da = da.sel(level=300)
        by_year[y] = da.load()
        ds.close()
    return by_year


def episode_anom(by_year, clim, window_for, cases):
    """Per-episode window-mean anomaly map."""
    out = {}
    for case in cases:
        s0, s1 = window_for(case)
        y = int(str(case)[:4]) if str(case)[:4].isdigit() else 2026
        if y not in by_year:
            continue
        da = by_year[y]
        t = pd.to_datetime(da['time'].values)
        wd = (t >= s0) & (t <= s1)
        if wd.sum() == 0:
            continue
        sub = da.isel(time=np.where(wd)[0])
        doy = sub['time'].dt.dayofyear
        anom = (sub - clim.sel(dayofyear=doy)).mean('time')
        out[str(case)] = anom
    return out


def main():
    cases, targets, meta, window_for = load_targets_and_windows()
    em = pd.read_csv(OUT / 'kinematic_entry_n48_episode_means.csv', dtype={'case': str})
    q1, q2 = em.frac_asc.quantile([1 / 3, 2 / 3])
    high = em[em.frac_asc >= q2].case.tolist()
    low = em[em.frac_asc <= q1].case.tolist()
    print(f'high n={len(high)} (frac_asc>={q2:.3f}), low n={len(low)} (<= {q1:.3f})')

    specs = [('z300', 'up', 'Z300 (m)', 'RdBu_r'),
             ('u300', 'up', 'U300 jet (m/s)', 'RdBu_r'),
             ('pv', 'pv', 'PV @ 300 hPa (PVU)', 'RdBu_r')]

    fig, axes = plt.subplots(len(specs), 3, figsize=(15, 11))
    meta_rows = []
    for r, (var, src, lab, cmap) in enumerate(specs):
        print(f'loading {var} ...', flush=True)
        by_year = load_field(var, src)
        clim = doy_clim(by_year)
        anoms = episode_anom(by_year, clim, window_for, cases)
        scale = 1e6 if var == 'pv' else 1.0                      # PV SI -> PVU
        H = xr.concat([anoms[c] * scale for c in high if c in anoms], dim='ep')
        L = xr.concat([anoms[c] * scale for c in low if c in anoms], dim='ep')
        hbar, lbar = H.mean('ep'), L.mean('ep')
        diff = hbar - lbar
        tt, pp = ttest_ind(H.values, L.values, axis=0, equal_var=False)
        lon, lat = diff.longitude.values, diff.latitude.values

        for cidx, (fld, title) in enumerate([(hbar, f'HIGH frac_asc (n={H.ep.size})'),
                                             (lbar, f'LOW frac_asc (n={L.ep.size})'),
                                             (diff, 'HIGH - LOW')]):
            ax = axes[r, cidx]
            vmax = np.nanpercentile(np.abs(fld.values), 98)
            im = ax.pcolormesh(lon, lat, fld.values, cmap=cmap, vmin=-vmax, vmax=vmax, shading='auto')
            if cidx == 2:
                yy, xx = np.where(pp < 0.10)
                ax.scatter(lon[xx], lat[yy], s=0.6, c='k', alpha=0.25)
            # CA ridge box + ascent corridor marks
            ax.add_patch(plt.Rectangle((235, 32), 11, 10.5, fill=False, ec='lime', lw=1.2))
            ax.plot([200, 240, 240, 200, 200], [15, 15, 32, 32, 15], color='magenta', lw=0.9, ls='--')
            ax.set_title(f'{lab}\n{title}', fontsize=8.5)
            ax.set_xlim(150, 250); ax.set_ylim(lat.min(), 60)
            plt.colorbar(im, ax=ax, shrink=0.8, pad=0.02)
        # scalar summary: corridor-mean diff
        cm = diff.sel(latitude=slice(32, 15) if diff.latitude[0] > diff.latitude[-1] else slice(15, 32),
                      longitude=slice(200, 240)).mean().item()
        meta_rows.append(dict(field=var, corridor_high_minus_low=round(cm, 4),
                              frac_sig=float((pp < 0.10).mean())))
        print(f'  {var}: corridor (15-32N,200-240E) high-low = {cm:+.3f} {lab.split()[0]}, '
              f'{(pp<0.10).mean()*100:.0f}% of map p<0.10')

    fig.suptitle('Upstream dynamical structure: HIGH vs LOW kinematic-ascent-fraction episodes '
                 '(green=ridge box, magenta dash=ascent corridor; stipple p<0.10)', fontsize=11, y=1.0)
    fig.tight_layout()
    fig.savefig(OUT / 'frac_asc_dynamical_composite.png', dpi=150, bbox_inches='tight')
    pd.DataFrame(meta_rows).to_csv(OUT / 'frac_asc_dynamical_composite_meta.csv', index=False)
    print(f'saved -> {OUT / "frac_asc_dynamical_composite.png"}')
    print(f'saved -> {OUT / "frac_asc_dynamical_composite_meta.csv"}')


if __name__ == '__main__':
    main()
