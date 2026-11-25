#!/usr/bin/env python3
"""Peek at a member inside a zip without extracting to disk. stdlib only.
Usage: python3 -I peek_in_zip.py <zip> <member> [nlines]"""
import sys, zipfile, gzip, io, collections
zp, member = sys.argv[1], sys.argv[2]
n = int(sys.argv[3]) if len(sys.argv) > 3 else 10
with zipfile.ZipFile(zp) as z:
    with z.open(member) as fh:
        data = fh.read()
if member.endswith('.gz'):
    data = gzip.decompress(data)
txt = io.TextIOWrapper(io.BytesIO(data), encoding='utf-8', errors='replace')
lines = []
for i, line in enumerate(txt):
    if i < n:
        lines.append(line.rstrip('\n'))
    else:
        break
print(f"== {member}  ({len(data)} bytes uncompressed)")
for l in lines:
    print("   ", l)
