#!/usr/bin/env bash
# Reproduce ALL of Phase 1: the executable decision contract, its tests, and the real-data
# Tier B bone smoke test. Fast (no network, no large matrices); safe to re-run.
#
# Usage:  scripts/phase1/run_phase1.sh
# Env:    OSARC_PY (default: the osarc-cart env)
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
cd "$repo"
export OSARC_PY="${OSARC_PY:-$HOME/miniforge3/envs/osarc-cart/bin/python}"
py="$OSARC_PY"
[[ -x "$py" ]] || { echo "ERROR: set OSARC_PY to the osarc-cart python" >&2; exit 1; }

ts="$(date -u +%Y%m%dT%H%M%S)"
log="data/interim/phase1/logs/run_phase1_${ts}.log"
mkdir -p "$(dirname "$log")"
exec > >(tee -a "$log") 2>&1

echo "== run_phase1 ${ts}Z =="
echo "-- configuration integrity (the engine refuses to load on a mismatch)"
"$py" - <<'PY'
import sys; sys.path.insert(0, "src")
from scoring import contract as K
c = K.load()
for name, h in sorted(c.hashes.items()):
    print(f"   {name:<18} {h}")
print(f"   benchmarks status: {c.benchmarks['status']} ({c.benchmarks['frozen_on']})")
PY

echo "-- Tier B bone smoke test (GSE253355 Table S2 only; not ingestion)"
"$py" -I scripts/phase1/bone_smoke_test.py . data/interim/phase1/bone_smoke_test.tsv

echo "-- test suite"
"$py" -m pytest tests/ -q

echo "== run_phase1 done; log: $log =="
