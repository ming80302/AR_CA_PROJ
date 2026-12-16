#!/usr/bin/env python3
# Ming Ge / Claude, Dec 2026
#
# Extend get_upstream_pacific.py's SST field further south, from its existing 15N
# floor down past the equator, to resolve the 15N censoring found in
# CA_ridging_persistence_sst_moisture_source.ipynb: 66% of March 20's low-level
# (boundary-layer, moisture-uptake) trajectory legs, and the deepest-tropical seeds
# specifically (the ones this project's established deep-tropical-inflow pathway is
# about), sit south of 15N and had zero SST data to sample.
#
# Single surface variable only (SST), not the full 8-field upstream_pacific set --
# much cheaper than get_upstream_pv_theta_south_ext.py's 4-variable pressure-level
# pull, and small enough to run directly rather than needing a PBS job.
#
# LAT_N=16.0 deliberately overlaps the existing domain's 15N edge by one degree
# (not a hard seam at 15.0), mirroring get_upstream_pv_theta_south_ext.py's and
# get_z300_south_ext.py's convention, so the merge can be checked for continuity.
#
# Usage:  python get_sst_south_ext.py <year>
#
# Output: one NetCDF file per year with SST over the extended southern band, to be
# concatenated with upstream_pacific_<year>.nc's own `sst` variable along latitude.

import os
import sys
import glob

import pandas as pd
import xarray as xr

dir_sfc = '/glade/campaign/collections/rda/data/d633000/e5.oper.an.sfc/'
dir_o = '/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/'

# Southern extension band: equator + a few degrees' buffer, up to a 1-degree
# overlap with get_upstream_pacific.py's existing 15N floor.
LAT_S, LAT_N = -5.0, 16.0
LON_W, LON_E = 140.0, 250.0   # matches get_upstream_pacific.py exactly

MONTHS = [1, 2, 3, 4]  # matches get_upstream_pacific.py


def extract_monthly_var(year, varcode, varname, out_name):
    """Same convention as get_upstream_pacific.py's extract_monthly_var: one file
    per month, subset the (extended-south) domain, resample hourly -> daily mean."""
    month_das = []
    for month in MONTHS:
        yyyymm = f'{year}{month:02d}'
        pattern = os.path.join(dir_sfc, yyyymm, f'e5.oper.an.sfc.{varcode}.ll025sc.*.nc')
        flnms = sorted(glob.glob(pattern))
        if not flnms:
            print(f'WARNING: no files found for {yyyymm} ({varcode})')
            continue
        assert len(flnms) == 1, (
            f'expected exactly one monthly file for {yyyymm} ({varcode}), found {len(flnms)}: {flnms}'
        )
        with xr.open_dataset(flnms[0], engine='netcdf4') as ds:
            da = ds[varname].sel(
                latitude=slice(LAT_N, LAT_S),
                longitude=slice(LON_W, LON_E),
            ).load()
        month_das.append(da.resample(time='1D').mean())
    out = xr.concat(month_das, dim='time').sortby('time')
    day_strs = [d.strftime('%Y%m%d') for d in pd.to_datetime(out.time.values)]
    return out.rename(out_name), day_strs


def main():
    year = int(sys.argv[1])
    flnm_o = os.path.join(dir_o, f'sst_south_ext_{year}.nc')
    if os.path.isfile(flnm_o):
        print(flnm_o, 'already exists, skipping')
        return

    print(f'{year}: extracting SST, extended south (lat {LAT_S}-{LAT_N}) ...')
    sst, sst_days = extract_monthly_var(year, '128_034_sstk', 'SSTK', 'sst')
    sst = sst - 273.15
    sst.attrs.update(units='degC', description='daily-mean sea surface temperature (NaN over land)')

    ds_out = sst.to_dataset()
    ds_out.attrs['script'] = 'get_sst_south_ext.py'
    ds_out.attrs['box'] = f'lat {LAT_S}-{LAT_N}, lon {LON_W}-{LON_E} (Pacific-North America, extended south)'
    ds_out.attrs['months'] = 'Jan-Apr'
    ds_out.attrs['purpose'] = ('Southern extension of upstream_pacific_<year>.nc\'s sst variable, to resolve '
                                'the 15N domain-floor censoring found in '
                                'CA_ridging_persistence_sst_moisture_source.ipynb. 1-degree overlap (15-16N) '
                                'with the parent field for continuity checking.')

    print(flnm_o)
    ds_out.to_netcdf(flnm_o)
    print(f'{len(sst_days)} days written, shape {sst.shape}')


if __name__ == '__main__':
    main()
