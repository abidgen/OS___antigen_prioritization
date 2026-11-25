#!/usr/bin/env python3
"""List a zip's central directory WITHOUT extracting. stdlib only.
Usage: python3 -I ziplist.py <zip> [max_entries]"""
import sys, zipfile, os, collections

p = sys.argv[1]
cap = int(sys.argv[2]) if len(sys.argv) > 2 else 400

with zipfile.ZipFile(p) as z:
    infos = z.infolist()

print(f"== {os.path.basename(p)}  entries={len(infos)}")

# extension census
ext = collections.Counter()
tot = 0
for i in infos:
    if i.is_dir():
        continue
    e = os.path.splitext(i.filename)[1].lower()
    if e in ('.gz', '.bz2', '.zst'):
        e = os.path.splitext(os.path.splitext(i.filename)[0])[1].lower() + e
    ext[e or '<none>'] += 1
    tot += i.file_size
print(f"-- uncompressed total: {tot/1e9:.2f} GB")
print("-- extension census (count, total MB):")
bytes_by_ext = collections.Counter()
for i in infos:
    if i.is_dir():
        continue
    e = os.path.splitext(i.filename)[1].lower()
    if e in ('.gz', '.bz2', '.zst'):
        e = os.path.splitext(os.path.splitext(i.filename)[0])[1].lower() + e
    bytes_by_ext[e or '<none>'] += i.file_size
for e, c in ext.most_common():
    print(f"   {e:<16} {c:>6}  {bytes_by_ext[e]/1e6:>12.1f} MB")

# top-level layout
tops = collections.Counter()
for i in infos:
    tops[i.filename.split('/')[0]] += 1
print(f"-- top-level members: {len(tops)}")
for t, c in tops.most_common(40):
    print(f"   {t}  ({c})")

print("-- entries (name, uncompressed MB), largest first:")
for i in sorted((x for x in infos if not x.is_dir()), key=lambda x: -x.file_size)[:cap]:
    print(f"   {i.file_size/1e6:>10.2f} MB  {i.filename}")
