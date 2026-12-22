#!/bin/bash
# Single command that re-checks everything the proof relies on. Needs only python3 (>= 3.8), no packages.
set -u; cd "$(dirname "$0")"; rc=0
echo "== A. polynomial identities of Lemma 4"; python3 stageB/check_razborov_algebra.py || rc=1
echo "== B. self-test of the verifier: a genuine certificate accepted, tampered copies and a forged file rejected"
python3 stageB/verify_cells.py --selftest stageB/certificates/k10_f3fd97a0.jsonl.xz || rc=1   # 104 leaves
echo "== C. all cores with 3..13 vertices, the Vega graphs of index 2 and the Clebsch graph"; python3 stageB/verify_all.py 13 || rc=1
if [ $rc = 0 ]; then echo "EVERYTHING VERIFIED"; else echo "VERIFICATION FAILED"; fi; exit $rc
