#!/usr/bin/env python
"""
H2 item 1 -- resolve whether March 2026's upstream trough reaches south of 20N,
WITHOUT the single-longitude meridional slice that made the existing answer
ambiguous (CA_ridging_persistence_trough_latitude.ipynb reads 52.5N at 204E under
its default tiebreak vs 21.75N under an alternate, and the 204E anchor itself is
untested for stability). This script replaces that with three diagnostics:

  (A) 2D TROUGH DETECTION. Find local minima of the onset-window-mean Z300 ANOMALY
      over the full -5..65N x 140..250E domain (minimum_filter), so each trough is
      located at its own (lon, lat) instead of being forced onto one longitude.
      Report every center, its depth, and whether it sits south of 20N.

  (B) ONSET-WINDOW LONGITUDE STABILITY. Recompute (A) for the onset window shifted
      -2,-1,0,+1,+2 days and report how far the dominant upstream trough center
      moves. This directly tests the untested "65-70 deg swing" conjecture: if the
      southern center is stable under +/-1-2 day shifts it is a real feature; if it
      jumps, the single-longitude ambiguity was partly a window-selection artifact.

  (C) TUTT TEST. For any trough center south of ~25N, test the tropical-upper-
      tropospheric-trough identity (distinct from a mid-latitude jet trough):
        - closed cyclonic circulation: 300 hPa relative vorticity > 0 (NH) at the
          center, i.e. a genuine cyclonic cell, not just an anomaly dip;
        - equatorward easterly shear: U300 < 0 (easterly) on the center's SOUTH side;
        - upper-level structure: the feature is stronger aloft -- |PV| or the trough
          signature intensifies 500 -> 300 hPa (TUTTs are upper-tropospheric).

Data (already on disk, NO new fetch, NOT an HPC job -- reads a handful of year files;
run on a Casper compute node, not a login node, for the climatology build):
  upstream_pacific_<y>.nc        z300,u300,v300   15-65N
  z300_south_ext_<y>.nc          z300             -5..16N
  upstream_pv_theta[_south_ext]_<y>.nc  pv,u,v (300 & 500 hPa)  15-65N / -5..16N

Climatology/anomaly convention is reused verbatim from trough_latitude.ipynb
(lib.climatology_dict, 5-day window, 1990-2025 fit, 2026 held out).

Usage:
  python trough_2d_tracking_tutt.py --smoke     # 2026 only, skip historical context
  python trough_2d_tracking_tutt.py             # full (2026 + optional hist percentile)
  python trough_2d_tracking_tutt.py --onset-start 2026-03-11 --window 5

Outputs: research_review/trough_2d_tracking_march2026.csv  (+ _stability.csv) and a
figure research_review/trough_2d_tracking_march2026.png. Prints a one-line verdict.
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
os.environ.setdefault('PROJ_DATA', str(Path(sys.prefix) / 'share' / 'proj'))
import ca_blocking_lib as lib  # noqa: E402

from scipy.ndimage import minimum_filter  # noqa: E402

DATA_DIR = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
OUT_DIR = SCRIPT_DIR.parent / 'research_review'
FIT_YEARS = list(range(1990, 2026))     # 2026 held out
CLIM_WINDOW = 5
A_EARTH = 6_371_000.0

# Upstream region of interest for the trough (the CA ridge sits downstream, ~235-246E).
# Detection runs over the whole domain; troughs are REPORTED within this UPSTREAM
# window so the ridge's own flank (>=220E) and far-western features don't crowd the
# table. The old single-slice ambiguity was at 204E, which sits inside this window.
ROI_LON = (170.0, 220.0)
ROI_LAT = (-5.0, 65.0)
EDGE_MARGIN_DEG = 1.5       # drop centers within this of the domain's lat edges
                            # (-5N / 65N): minimum_filter(mode='nearest') manufactures
                            # spurious minima at the domain wall (the floor/ceiling
                            # artifact the single-slice method also suffered).
TROUGH_MIN_DEPTH_M = 25.0   # anomaly must be at least this negative to count as a trough
SOUTH_OF = 20.0             # the clause under test: does a trough reach south of this?
TUTT_LAT_MAX = 25.0         # test TUTT identity for centers equatorward of this


def load_full_domain():
    """Full -5..65N Z300 (z-anom capable), U300, V300, and PV/U/V at 300 & 500 hPa,
    concatenating the main (15-65N) and south-extended (-5..16N) streams and
    de-duplicating the 15-16N overlap."""
    years = FIT_YEARS + [2026]

    def concat_lat(main, south, var):
        a = main[var]
        b = south[var]
        out = xr.concat([b, a], dim='latitude')
        # dedup latitude (15,16 appear in both), keep ascending
        _, idx = np.unique(out.latitude.values, return_index=True)
        out = out.isel(latitude=idx).sortby('latitude')
        return out

    # Z300 needs ALL years (the calendar-day climatology / anomaly is built from them).
    up = lib.open_yearly_dataset([DATA_DIR / f'upstream_pacific_{y}.nc' for y in years])
    z_s = lib.open_yearly_dataset([DATA_DIR / f'z300_south_ext_{y}.nc' for y in years])
    z300 = concat_lat(up, z_s, 'z300').sortby('longitude').load()

    # u, v, pv at 300 & 500 hPa are ONLY used for the TUTT test of the single 2026 onset
    # window, so load 2026 alone -- loading all 37 years of the (large) pv_theta files
    # would be a pointless ~13 GB / heavy I/O. (upstream_pacific's u300/v300 are
    # redundant with pv_theta's u@300, so not used.)
    FIELD_YEARS = [2026]
    pv_n = lib.open_yearly_dataset([DATA_DIR / f'upstream_pv_theta_{y}.nc' for y in FIELD_YEARS])
    pv_s = lib.open_yearly_dataset([DATA_DIR / f'upstream_pv_theta_south_ext_{y}.nc' for y in FIELD_YEARS])
    fields = {}
    for var in ['u', 'v', 'pv']:
        at = {}
        for lev in (300.0, 500.0):
            at[lev] = concat_lat(pv_n.sel(level=lev), pv_s.sel(level=lev), var).sortby('longitude').load()
        fields[var] = at
    return z300, fields


def build_anomaly(z300, onset_start, window):
    """Onset-window-mean Z300 anomaly over the full 2D domain, using the 1990-2025
    gridded calendar-day climatology (5-day pooling), 2026 held out of the fit."""
    tidx = pd.to_datetime(z300.time.values)
    fit_mask = np.isin(tidx.year, FIT_YEARS)
    clim = lib.climatology_dict(tidx[fit_mask], z300.values[fit_mask], window=CLIM_WINDOW,
                                compute_std=False)
    start = pd.Timestamp(onset_start)
    win_days = pd.date_range(start, start + pd.Timedelta(days=window - 1), freq='D')
    win = z300.sel(time=win_days)
    clim_win = lib.lookup_climatology(pd.DatetimeIndex(win.time.values), clim)
    anom = win.values.mean(axis=0) - clim_win.mean(axis=0)  # (lat, lon)
    return xr.DataArray(anom, coords={'latitude': z300.latitude, 'longitude': z300.longitude},
                        dims=['latitude', 'longitude'])


def detect_troughs_2d(anom, footprint_deg=7.5):
    """Local minima of the 2D anomaly field within the ROI. footprint_deg sets the
    neighborhood a point must be the minimum of (0.25-deg grid -> ~30 cells)."""
    lat = anom.latitude.values
    lon = anom.longitude.values
    dlat = abs(float(lat[1] - lat[0]))
    size = max(3, int(round(footprint_deg / dlat)))
    a = anom.values
    lat_lo, lat_hi = float(lat.min()), float(lat.max())
    mins = (a == minimum_filter(a, size=size, mode='nearest'))
    rows = []
    for j, i in zip(*np.where(mins)):
        la, lo, depth = float(lat[j]), float(lon[i]), float(a[j, i])
        if not (ROI_LAT[0] <= la <= ROI_LAT[1] and ROI_LON[0] <= lo <= ROI_LON[1]):
            continue
        if la <= lat_lo + EDGE_MARGIN_DEG or la >= lat_hi - EDGE_MARGIN_DEG:
            continue  # domain-edge artifact, not a genuine interior minimum
        if depth > -TROUGH_MIN_DEPTH_M:
            continue
        rows.append(dict(lat=round(la, 2), lon=round(lo, 2), depth_m=round(depth, 1),
                         south_of_20N=la < SOUTH_OF))
    df = pd.DataFrame(rows).sort_values('depth_m').reset_index(drop=True)
    return df


def rel_vorticity_300(u, v):
    """Spherical relative vorticity zeta = 1/(a cos) [ dv/dlon - d(u cos)/dlat ] at 300 hPa.
    u, v are (lat, lon) DataArrays, latitude ascending."""
    lat = np.deg2rad(u.latitude.values)
    lon = np.deg2rad(u.longitude.values)
    cos = np.cos(lat)[:, None]
    dv_dlon = np.gradient(v.values, lon, axis=1)
    ducos_dlat = np.gradient(u.values * np.cos(lat)[:, None], lat, axis=0)
    zeta = (dv_dlon - ducos_dlat) / (A_EARTH * np.maximum(cos, 1e-6))
    return xr.DataArray(zeta, coords=u.coords, dims=u.dims)


def tutt_test(center, fields):
    """Return TUTT diagnostics for a trough center (dict with lat/lon)."""
    la, lo = center['lat'], center['lon']
    # fields here are already reduced to onset-window means (lat,lon); see reduce_window()
    u3, v3, pv3 = fields['u'][300.0], fields['v'][300.0], fields['pv'][300.0]
    pv5 = fields['pv'][500.0]
    zeta = rel_vorticity_300(u3, v3)
    sel = dict(latitude=la, longitude=lo, method='nearest')
    zeta_c = float(zeta.sel(**sel))
    # equatorward (south) easterly shear: mean U300 over 3-7 deg south of center
    south_band = u3.sel(longitude=lo, method='nearest').sel(
        latitude=slice(max(ROI_LAT[0], la - 7), la - 1))
    u_south = float(south_band.mean()) if south_band.size else np.nan
    pv3_c = float(abs(pv3.sel(**sel)))
    pv5_c = float(abs(pv5.sel(**sel)))
    return dict(
        lat=la, lon=lo,
        zeta300_1e5=round(zeta_c * 1e5, 3),
        cyclonic=bool(zeta_c > 0),
        u300_south=round(u_south, 2),
        easterly_south=bool(u_south < 0),
        absPV300=round(pv3_c * 1e6, 3), absPV500=round(pv5_c * 1e6, 3),
        upper_intensified=bool(pv3_c > pv5_c),
    )


def reduce_window(fields, onset_start, window):
    """Reduce each (time,lat,lon) field to its onset-window mean (lat,lon)."""
    start = pd.Timestamp(onset_start)
    win_days = pd.date_range(start, start + pd.Timedelta(days=window - 1), freq='D')
    out = {}
    for var, levs in fields.items():
        out[var] = {lev: da.sel(time=win_days).mean('time') for lev, da in levs.items()}
    return out


def run(onset_start, window, smoke):
    OUT_DIR.mkdir(exist_ok=True)
    print(f'Loading full -5..65N fields (climatology build; run on a compute node)...', flush=True)
    z300, fields = load_full_domain()

    # (A) 2D trough detection for the baseline onset window
    anom = build_anomaly(z300, onset_start, window)
    troughs = detect_troughs_2d(anom)
    print(f'\n(A) 2D trough centers, onset {onset_start} +{window-1}d, ROI {ROI_LON}E x {ROI_LAT}N:')
    print(troughs.to_string(index=False) if len(troughs) else '  (none below depth threshold)')
    any_south = troughs['south_of_20N'].any() if len(troughs) else False
    troughs.to_csv(OUT_DIR / 'trough_2d_tracking_march2026.csv', index=False)

    # (B) onset-window longitude stability
    stab = []
    for shift in (-2, -1, 0, 1, 2):
        s = (pd.Timestamp(onset_start) + pd.Timedelta(days=shift)).strftime('%Y-%m-%d')
        a_s = build_anomaly(z300, s, window)
        t_s = detect_troughs_2d(a_s)
        deepest = t_s.iloc[0] if len(t_s) else None
        south = t_s[t_s.south_of_20N]
        deepest_south = south.iloc[0] if len(south) else None
        stab.append(dict(
            shift_days=shift, onset=s,
            deepest_lon=None if deepest is None else deepest.lon,
            deepest_lat=None if deepest is None else deepest.lat,
            deepest_south_lon=None if deepest_south is None else deepest_south.lon,
            deepest_south_lat=None if deepest_south is None else deepest_south.lat,
            n_south=int(len(south)),
        ))
    stab = pd.DataFrame(stab)
    print('\n(B) onset-window stability (does the trough longitude move?):')
    print(stab.to_string(index=False))
    if stab.deepest_lon.notna().any():
        lon_swing = np.nanmax(stab.deepest_lon.values.astype(float)) - np.nanmin(stab.deepest_lon.values.astype(float))
        print(f'    deepest-trough longitude swing over +/-2d: {lon_swing:.1f} deg')
    stab.to_csv(OUT_DIR / 'trough_2d_tracking_march2026_stability.csv', index=False)

    # (C) TUTT test for sub-25N centers
    wfields = reduce_window(fields, onset_start, window)
    sub = troughs[troughs.lat < TUTT_LAT_MAX] if len(troughs) else troughs
    tutt_rows = [tutt_test(dict(lat=r.lat, lon=r.lon), wfields) for r in sub.itertuples()]
    tutt = pd.DataFrame(tutt_rows)
    print(f'\n(C) TUTT test for centers south of {TUTT_LAT_MAX}N:')
    print(tutt.to_string(index=False) if len(tutt) else '  (no sub-25N trough center detected)')

    # verdict
    print('\n==== VERDICT ====')
    print(f'Does a genuine 2D trough reach south of {SOUTH_OF}N in the onset window? '
          f'{"YES" if any_south else "NO"}')
    if len(tutt):
        is_tutt = tutt.apply(lambda r: r.cyclonic and r.easterly_south and r.upper_intensified, axis=1)
        print(f'Of {len(tutt)} sub-25N center(s), {int(is_tutt.sum())} meet all 3 TUTT criteria '
              '(closed cyclonic + equatorward easterly + upper-intensified).')
    print(f'CSVs + figure -> {OUT_DIR}')
    _plot(anom, troughs, onset_start, window)
    return 0


def _plot(anom, troughs, onset_start, window):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 6))
    lon, lat = anom.longitude.values, anom.latitude.values
    m = ax.pcolormesh(lon, lat, anom.values, cmap='RdBu_r',
                      vmin=-np.nanmax(np.abs(anom.values)), vmax=np.nanmax(np.abs(anom.values)))
    ax.contour(lon, lat, anom.values, levels=[-60, -40, -20], colors='k', linewidths=0.5)
    if len(troughs):
        ax.scatter(troughs.lon, troughs.lat, c='lime', edgecolor='k', s=80, zorder=5,
                   label='2D trough centers')
    ax.axhline(SOUTH_OF, color='gray', ls='--', lw=1)
    ax.axvline(204.25, color='purple', ls=':', lw=1, label='old 204E single-slice anchor')
    ax.set(xlabel='lon (E)', ylabel='lat (N)',
           title=f'Z300 anomaly, onset {onset_start} +{window-1}d (2D trough detection)')
    ax.legend(loc='upper right', fontsize=8)
    fig.colorbar(m, ax=ax, label='Z300 anomaly (m)')
    fig.tight_layout()
    fig.savefig(OUT_DIR / 'trough_2d_tracking_march2026.png', dpi=130)
    print(f'figure -> {OUT_DIR / "trough_2d_tracking_march2026.png"}')


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--onset-start', default='2026-03-11',
                    help='March 2026 ridging onset (5-day window start); default 2026-03-11')
    ap.add_argument('--window', type=int, default=5, help='onset-window length in days')
    ap.add_argument('--smoke', action='store_true',
                    help='reserved; historical-population context (is a sub-20N upstream '
                         'trough climatologically common?) is a TODO, so --smoke == full for now')
    args = ap.parse_args()
    return run(args.onset_start, args.window, args.smoke)


if __name__ == '__main__':
    raise SystemExit(main())
