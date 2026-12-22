#!/usr/bin/env python3
"""verify_all.py -- checks Proposition 7 of DRAFT_PROOF.md: every core (twin-free maximal triangle-free graph)
with 3..N vertices, and every graph listed in named_graphs.NAMED (for example the Clebsch graph), has a certificate
file that verify_cells.py accepts. Standard library only.
usage: verify_all.py [N]            (default N = 13, certificates in stageB/certificates/)"""
import sys, os, glob, json, gzip, lzma, time
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import enumerate_cores as EC, verify_cells as VC, named_graphs as NG

def header(fn):
    """graph6 string of the first record; a file whose first line is unreadable matches no graph and is rejected in step [3]"""
    try:
        with (lzma.open if fn.endswith(".xz") else gzip.open)(fn, "rt") as f: g = json.loads(f.readline())["core"]
        VC.graph6(g); return g
    except Exception: return None

def missing(cores, files):
    """cores that are isomorphic to no certificate core"""
    C = EC.Classes()
    for g in files.values():
        if g: C.add(EC.from_g6(g), g)
    return [g for g in cores if C.find(EC.from_g6(g)) is None]

def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 13; t0 = time.time(); ok = True
    print("[1] enumeration of the cores"); res = EC.cores(N, True); cores = [g for n in range(3, N + 1) for g in res[n]]
    print(f"    {len(cores)} cores with 3..{N} vertices")
    print("[2] coverage: every core has a certificate file")
    files = {fn: header(fn) for fn in sorted(glob.glob(os.path.join(here, "certificates", "*.jsonl.*")))}
    miss = missing(cores, files); print(f"    {len(files)} files; cores without a file: {miss or 'none'}"); ok &= not miss
    fewer = {fn: g for fn, g in files.items() if g is None or missing(cores[:1], {fn: g})}   # drop the file(s) of the first core
    ctl = missing(cores, fewer) == cores[:1]
    print("    control (one file removed must be noticed):", "ok" if ctl else "FAIL"); ok &= ctl
    for name, A in NG.NAMED:
        C = EC.Classes()
        for fn, g in files.items():
            if g: C.add(EC.from_g6(g), os.path.basename(fn))
        tag = C.find(A); good = tag is not None and NG.triangle_free(A); ok &= good
        print(f"    {name} (built from its definition, {len(A)} vertices): {tag or 'NO FILE'}")
    print("[3] exact verification of all files")
    order = sorted(files, key=os.path.getsize, reverse=True); leaves = 0
    with Pool() as P:
        for good, msg in P.imap_unordered(VC.job, order):
            print("    " + msg, flush=True); ok &= good
            if good: leaves += int(msg.rsplit("=", 1)[1])
    print(f"    total leaves: {leaves}")
    print(f"RESULT: {f'ALL CORES WITH AT MOST {N} VERTICES CERTIFIED' if ok else 'FAILED'} ({time.time()-t0:.0f}s)"); return 0 if ok else 1

if __name__ == "__main__": sys.exit(main())
