'''Compares FOLDER/zarr/<v>.zarr with FOLDER/nc/<v>.nc (test/test_netcdf_output.jl): variables, dims, dtypes, values.'''
import sys, glob, os
import numpy as np, xarray as xr, h5py
d = sys.argv[1]; ok = True
for z in sorted(glob.glob(f'{d}/zarr/*.zarr')):
    n = os.path.basename(z)[:-5]
    a = xr.open_zarr(z, consolidated=False).load(); b = xr.open_dataset(f'{d}/nc/{n}.nc').load()
    same = set(a.variables) == set(b.variables)
    for k in a.variables:
        if k not in b.variables: continue
        va, vb = a[k], b[k]
        e = (va.dims != vb.dims) or (va.shape != vb.shape) or (np.nanmax(np.abs(va.values.astype(float) - vb.values.astype(float))) > 1e-6 if va.size else False)
        t = '' if va.dtype == vb.dtype else f' dtype {va.dtype} vs {vb.dtype}'
        u = {kk: vv for kk, vv in va.attrs.items() if kk not in ('_FillValue',)} != {kk: vv for kk, vv in vb.attrs.items() if kk not in ('_FillValue',)}
        if e or u or (t and k != 'time'):
            ok = False; print('  DIFF', n, k, va.dims, vb.dims, t, 'attrs' if u else '', 'values' if e else '')
    ok &= same
    f = h5py.File(f'{d}/nc/{n}.nc')
    print(n, 'OK' if same else 'variables differ', {k: (f[k].compression, f[k].shuffle) for k in f if f[k].ndim > 1 or k == 'x'} if 0 else '', {k: f[k].compression for k in f if f[k].ndim > 1})
print('ALL OK' if ok else 'FAIL')
