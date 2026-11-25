#!/usr/bin/env python3
"""Structure-only inspection of an h5ad: no matrix load. Usage: inspect_h5ad.py <file>"""
import sys, h5py, numpy as np

p = sys.argv[1]
f = h5py.File(p, 'r')
print("top-level:", list(f.keys()))
print("encoding:", dict(f.attrs).get('encoding-type'), dict(f.attrs).get('encoding-version'))

def read_index(grp):
    idxname = grp.attrs.get('_index', 'index')
    if isinstance(idxname, bytes): idxname = idxname.decode()
    d = grp[idxname][:]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in d])

var = read_index(f['var'])
obs = read_index(f['obs'])
print(f"\nn_obs = {len(obs):,}   n_var = {len(var):,}")
print("\nvar columns:", [k for k in f['var'].keys()])
print("obs columns:", [k for k in f['obs'].keys()])
print("\nlayers:", list(f['layers'].keys()) if 'layers' in f else [])
print("obsm:", list(f['obsm'].keys()) if 'obsm' in f else [])

print(f"\n== FULL var (gene/probe panel), {len(var)} features ==")
sv = sorted(var)
for i in range(0, len(sv), 8):
    print("  " + " ".join(f"{x:<16}" for x in sv[i:i+8]))
