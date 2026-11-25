#!/usr/bin/env python3
"""Print categorical obs columns of an h5ad without loading X."""
import sys, h5py, numpy as np, collections
f = h5py.File(sys.argv[1], 'r')
cols = sys.argv[2].split(',')
obs = f['obs']
for c in cols:
    if c not in obs:
        print(f"-- {c}: ABSENT"); continue
    node = obs[c]
    if isinstance(node, h5py.Group) and 'categories' in node:
        cats = [x.decode() if isinstance(x, bytes) else x for x in node['categories'][:]]
        codes = node['codes'][:]
        cnt = collections.Counter(codes)
        print(f"\n== {c}  ({len(cats)} categories)")
        for i, n in sorted(cnt.items(), key=lambda kv: -kv[1]):
            name = cats[i] if 0 <= i < len(cats) else f"<code {i}>"
            print(f"   {n:>8,}  {name}")
    else:
        d = node[:]
        if d.dtype.kind in 'fiu':
            d = d[~np.isnan(d)] if d.dtype.kind == 'f' else d
            print(f"\n== {c}  numeric  n={len(d):,} min={d.min():.3f} "
                  f"q25={np.percentile(d,25):.3f} med={np.percentile(d,50):.3f} "
                  f"q75={np.percentile(d,75):.3f} max={d.max():.3f}")
        else:
            vals = [x.decode() if isinstance(x, bytes) else x for x in d]
            cnt = collections.Counter(vals)
            print(f"\n== {c}  ({len(cnt)} distinct)")
            for v, n in cnt.most_common(30):
                print(f"   {n:>8,}  {v}")
