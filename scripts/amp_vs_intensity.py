"""Population amplitude-vs-ridge-intensity regression (H2 tracker item 5).

Tests the origins-notebook conjecture that March 2026's weak upstream
trough-to-ridge amplitude + record ridge is a "residual pointing toward diabatic
forcing." Reuses the VALIDATED band-swept amplitude diagnostic from
CA_2026_upstream_mechanism_composite.ipynb (band_profile + pick_trough_ridge,
incl. its 2026-12-02 edge-pinning fix), applied to the full n=48 historical
Z500-ridging population + March 2026 + Late Feb 2026.

Result (2026-12-20): deflationary for the diabatic inference.
  - amplitude->intensity: rho=-0.13 (p=0.39, R2=0.02); amplitude->duration
    rho=+0.06 (p=0.69) -- NO population relationship, band-robust.
  - March amp=101 m (2nd pct, band-robust 0-8th pct); ridge 100th pct;
    out-of-sample residual +3.8 SD (intensity) / +6.1 SD (duration).
  - Because the fit is flat and March is the most intense ridge, the residual is
    near-tautological: "unexplained by amplitude" is NOT "explained by diabatics."

Run: python scripts/amp_vs_intensity.py   (reads only local upstream_pacific_*.nc)
"""
import numpy as np, pandas as pd, xarray as xr
from pathlib import Path
from scipy.signal import argrelextrema
from scipy.stats import spearmanr, linregress

DATA_DIR = Path('/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking')
BAND_LAT = slice(55, 45)              # default 45-55N band (origins-notebook default)
ONSET_DAYS = 4                        # 5-day onset window [start, start+4]

# --- WY2026 Z500 ridging episode onsets (from the project catalog / dt_theta.ipynb) ---
MAR_START, MAR_PEAK, MAR_DUR = '2026-03-11', 2.715996, 19
FEB_START, FEB_PEAK, FEB_DUR = '2026-02-23', 1.935595, 7


def cos_weighted_mean(da, dims=('latitude', 'longitude')):
    w = np.cos(np.deg2rad(da.latitude))
    return da.weighted(w).mean(dim=dims)


def band_profile(window, band_lat=BAND_LAT):
    sub = window.z300.mean(dim='time').sel(latitude=band_lat)
    band = cos_weighted_mean(sub, dims='latitude')
    smooth = pd.Series(band.values).rolling(5, center=True, min_periods=1).mean().values
    return band.longitude.values, band.values, smooth


def pick_trough_ridge(lon, val, smooth, order=10):
    """Verbatim from CA_2026_upstream_mechanism_composite.ipynb cell 20 (edge-pinning fix)."""
    n = len(lon)
    is_interior = lambda i: 1 < i < n - 2
    interior_idx = [i for i in range(n) if is_interior(i)]
    mins = [i for i in argrelextrema(smooth, np.less_equal, order=order)[0] if is_interior(i)]
    if mins:
        trough_i, teh = min(mins, key=lambda i: val[i]), False
    elif interior_idx:
        trough_i, teh = min(interior_idx, key=lambda i: val[i]), False
    else:
        trough_i, teh = int(np.argmin(val)), True
    maxs = [i for i in argrelextrema(smooth, np.greater_equal, order=order)[0]
            if lon[i] > lon[trough_i] and is_interior(i)]
    if maxs:
        ridge_i, reh = max(maxs, key=lambda i: val[i]), False
    else:
        after = [i for i in interior_idx if lon[i] > lon[trough_i]]
        if after:
            ridge_i, reh = max(after, key=lambda i: val[i]), False
        else:
            ridge_i, reh = trough_i + int(np.argmax(val[trough_i:])), True
    return trough_i, ridge_i, teh, reh


def amplitude(start_date, ds, band_lat=BAND_LAT):
    w = ds.sel(time=slice(pd.Timestamp(start_date),
                          pd.Timestamp(start_date) + pd.Timedelta(days=ONSET_DAYS)))
    lon, val, smooth = band_profile(w, band_lat=band_lat)
    ti, ri, teh, reh = pick_trough_ridge(lon, val, smooth)
    return float(val[ri] - val[ti]), (teh or reh)


def main():
    ev = pd.read_csv(DATA_DIR / 'ca_z500_t700_events_1990-2025_detrended_mindur5.csv',
                     parse_dates=['start_date', 'end_date'])
    ev = ev[(ev.variable == '500 hPa height (ridging)') & (ev.threshold_sd == 1)].reset_index(drop=True)
    print(f'n historical Z500 ridging episodes (threshold_sd=1): {len(ev)}')

    cache, rows = {}, []
    for r in ev.itertuples():
        y = r.start_date.year
        if y not in cache:
            cache[y] = xr.open_dataset(DATA_DIR / f'upstream_pacific_{y}.nc').z300.load().to_dataset(name='z300')
        amp, edge = amplitude(r.start_date, cache[y])
        rows.append(dict(start=r.start_date.date(), dur=r.duration_days, peak=r.peak_sanom, amp=amp, edge=edge))
    df = pd.DataFrame(rows)

    ds26 = xr.open_dataset(DATA_DIR / 'upstream_pacific_2026.nc').z300.load().to_dataset(name='z300')
    MAR = dict(peak=MAR_PEAK, dur=MAR_DUR, amp=amplitude(MAR_START, ds26)[0])
    FEB = dict(peak=FEB_PEAK, dur=FEB_DUR, amp=amplitude(FEB_START, ds26)[0])
    print(f"March 2026 amp={MAR['amp']:.0f} m; Late Feb amp={FEB['amp']:.0f} m")

    def report(yname):
        sub = df[~df.edge]
        x, y = sub.amp.values, sub[yname].values
        rho, p = spearmanr(x, y)
        lr = linregress(x, y)
        sd = (y - (lr.intercept + lr.slope * x)).std(ddof=2)
        for lab, d in [('March', MAR), ('Late Feb', FEB)]:
            pred = lr.intercept + lr.slope * d['amp']
            print(f"  {yname}~amp: rho={rho:+.3f} p={p:.2f} R2={lr.rvalue**2:.3f} | "
                  f"{lab} amp={d['amp']:.0f}m ({(x<d['amp']).mean()*100:.0f}pct) "
                  f"{yname}={d[yname]:.2f} resid={d[yname]-pred:+.2f} ({(d[yname]-pred)/sd:+.1f}SD)")

    print(f'\nedge-clean n={int((~df.edge).sum())}; hist amp min/med/max='
          f'{df[~df.edge].amp.min():.0f}/{df[~df.edge].amp.median():.0f}/{df[~df.edge].amp.max():.0f} m')
    report('peak')
    report('dur')

    print('\nBAND SENSITIVITY (peak~amp):')
    for b in [slice(55, 45), slice(60, 50), slice(55, 40), slice(50, 45)]:
        xs, ys = [], []
        for r in ev.itertuples():
            a, e = amplitude(r.start_date, cache[r.start_date.year], band_lat=b)
            if not e:
                xs.append(a); ys.append(r.peak_sanom)
        xs, ys = np.array(xs), np.array(ys)
        rho, p = spearmanr(xs, ys); lr = linregress(xs, ys)
        ma = amplitude(MAR_START, ds26, band_lat=b)[0]
        sd = (ys - (lr.intercept + lr.slope * xs)).std(ddof=2)
        print(f'  band {b.start}-{b.stop}N: rho={rho:+.3f} p={p:.2f} R2={lr.rvalue**2:.3f} | '
              f'March amp={ma:.0f}m ({(xs<ma).mean()*100:.0f}pct) '
              f'resid={MAR_PEAK-(lr.intercept+lr.slope*ma):+.2f} ({(MAR_PEAK-(lr.intercept+lr.slope*ma))/sd:+.1f}SD)')


if __name__ == '__main__':
    main()
