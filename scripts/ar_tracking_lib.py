"""AR object detection + frame-to-frame tracking helpers, factored out of
CA_ridging_persistence_ar_object_tracking.ipynb (where this logic was developed and
validated) so a second notebook (CA_ridging_persistence_sst_moisture_source.ipynb) can
reuse the identical, already-reviewed classification rather than re-deriving or
copy-pasting it. No logic changes from the original notebook cell -- a straight
extraction.
"""

import gc

import numpy as np
import pandas as pd
from scipy import ndimage

G = 9.80665
FETCH_LEVELS = [1000.0, 925.0, 850.0, 700.0, 600.0, 500.0, 400.0, 300.0, 250.0, 200.0, 150.0]
MIN_LEN_KM, MIN_ASPECT = 1500.0, 1.75  # relaxed criteria -- see the AR-tracking notebook's Section 1
GAP_TOLERANCE_HR = 3
km_per_deg_lat = 111.0


def km_per_deg_lon(lat_deg):
    return 111.0 * np.cos(np.deg2rad(lat_deg))


def compute_ivt_window(ds, t_lo, t_hi):
    win = ds.sel(time=slice(t_lo, t_hi))
    qf = win['q'].transpose('time', 'level', 'latitude', 'longitude').values.astype(np.float64)
    uf = win['u'].transpose('time', 'level', 'latitude', 'longitude').values.astype(np.float64)
    vf = win['v'].transpose('time', 'level', 'latitude', 'longitude').values.astype(np.float64)
    p_pa = win.level.values * 100.0
    qu = np.trapezoid(qf * uf, x=p_pa, axis=1) / G
    qv = np.trapezoid(qf * vf, x=p_pa, axis=1) / G
    ivt = np.sqrt(qu ** 2 + qv ** 2)
    del qf, uf, vf, qu, qv
    gc.collect()
    return ivt, win.time.values, win.latitude.values, win.longitude.values


def object_geometry(ys, xs, lat2d, lon2d):
    # PCA-based major/minor axis length (km) of a connected-component pixel set.
    lat_pts, lon_pts = lat2d[ys, xs], lon2d[ys, xs]
    y_km = (lat_pts - lat_pts.mean()) * km_per_deg_lat
    x_km = (lon_pts - lon_pts.mean()) * km_per_deg_lon(lat_pts.mean())
    pts = np.column_stack([x_km, y_km])
    evals, evecs = np.linalg.eigh(np.cov(pts.T))
    order = np.argsort(evals)[::-1]
    proj_major = pts @ evecs[:, order[0]]
    proj_minor = pts @ evecs[:, order[1]]
    length = proj_major.max() - proj_major.min()
    width = max(proj_minor.max() - proj_minor.min(), 1e-6)
    return length, width


def detect_ar_objects(ivt, lat, lon, ar_thresh, min_length_km=MIN_LEN_KM, min_aspect=MIN_ASPECT):
    # Per-timestep connected-component IVT labeling + geometric AR filter.
    # Returns (time, lat, lon) int array: 0 = not AR-like, >0 = per-frame raw component id
    # (not yet linked across time -- see track_objects_gap_tolerant).
    lon2d, lat2d = np.meshgrid(lon, lat)
    nt = ivt.shape[0]
    ar_labels = np.zeros_like(ivt, dtype=np.int32)
    stats_rows = []
    for ti in range(nt):
        mask = ivt[ti] > ar_thresh
        lbl, n = ndimage.label(mask, structure=np.ones((3, 3)))
        keep_id, out = 0, np.zeros_like(lbl)
        for i in range(1, n + 1):
            ys, xs = np.where(lbl == i)
            if len(ys) < 3:
                continue
            length, width = object_geometry(ys, xs, lat2d, lon2d)
            if length >= min_length_km and length / width >= min_aspect:
                keep_id += 1
                out[ys, xs] = keep_id
                stats_rows.append(dict(t=ti, raw_id=keep_id, npix=len(ys),
                                        length_km=length, width_km=width, aspect=length / width))
        ar_labels[ti] = out
    return ar_labels, pd.DataFrame(stats_rows)


def track_objects_gap_tolerant(ar_labels, min_overlap_frac=0.05, gap_tolerance=GAP_TOLERANCE_HR):
    # Frame-to-frame object tracking by pixel-mask overlap, with a short gap tolerance so a
    # single real AR that briefly narrows below the geometric cut for 1-3 hours isn't severed
    # into a fresh ID. A component is linked to whichever still-active lineage (last seen within
    # gap_tolerance frames) its mask overlaps most, if that overlap exceeds min_overlap_frac of
    # its own area; otherwise it starts a new lineage.
    nt = ar_labels.shape[0]
    tracked = np.zeros_like(ar_labels)
    next_id = 1
    active = {}  # id -> (mask, last_seen_ti)
    for ti in range(nt):
        raw = ar_labels[ti]
        out = np.zeros_like(raw)
        active = {k: v for k, v in active.items() if ti - v[1] <= gap_tolerance}
        used = set()
        for rid in np.unique(raw[raw > 0]):
            comp_mask = raw == rid
            area = comp_mask.sum()
            best_id, best_frac = 0, 0.0
            for aid, (amask, _) in active.items():
                if aid in used:
                    continue
                frac = np.logical_and(comp_mask, amask).sum() / area
                if frac > best_frac:
                    best_frac, best_id = frac, aid
            assigned = best_id if best_frac >= min_overlap_frac else next_id
            if assigned == next_id:
                next_id += 1
            out[comp_mask] = assigned
            active[assigned] = (comp_mask, ti)
            used.add(assigned)
        tracked[ti] = out
    return tracked, next_id - 1


def lookup_tracked_id(step_sub, tracked, time_vals, lat, lon):
    t0 = time_vals[0]
    dt_hr = (time_vals[1] - time_vals[0]) / np.timedelta64(1, 'h')
    t_idx = np.clip(np.round(((step_sub.time.values - t0) / np.timedelta64(1, 'h')) / dt_hr).astype(int),
                     0, len(time_vals) - 1)
    lat_idx = np.clip(np.round((step_sub.lat.values - lat[0]) / (lat[1] - lat[0])).astype(int), 0, len(lat) - 1)
    lon_idx = np.clip(np.round((step_sub.lon.values - lon[0]) / (lon[1] - lon[0])).astype(int), 0, len(lon) - 1)
    return tracked[t_idx, lat_idx, lon_idx]
