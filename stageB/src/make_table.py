#!/usr/bin/env python3
"""make_table.py verify_all_output.txt -- the table of certificates of DRAFT_PROOF.md, from the output of verify_all.py"""
import sys, os, glob, re
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import enumerate_cores as E, named_graphs as N, verify_cells as VC, verify_all as VA
leaves = dict(re.findall(r"ACCEPT (\S+) k=\d+ leaves=(\d+)", open(sys.argv[1]).read()))
def andrasfai(i):
    n = 3 * i - 1; return N.from_edges(range(n), [(a, b) for a in range(n) for b in range(a) if i <= a - b <= 2 * i - 1])
names = [(n.replace("Vega 2 - {y,r0}", "Υ₂−{y,r₀} (Grötzsch graph)").replace("Vega 2 - y", "Υ₂−y").replace("Vega 2", "Υ₂").replace("C5", "C₅ = Γ₂"), A) for n, A in N.NAMED if n != "Vega 2 - r0"]
names += [("Γ₃", andrasfai(3)), ("Γ₄", andrasfai(4))]; C = E.Classes()
for n, A in names: C.add(A, n)
rows = []
for fn in glob.glob(os.path.join(VA.here, "certificates", "*")):
    g = VA.header(fn); A = E.from_g6(g); n = len(A); Ed = {frozenset((u, v)) for u in range(n) for v in range(u + 1, n) if A[u] >> v & 1}
    rows.append((n, len(Ed), g, len(VC.automorphisms(n, Ed)), int(leaves[g]), C.find(A) or "", os.path.basename(fn)))
print("| k | edges | graph6 | automorphisms | leaves | name | file |\n|---|---|---|---|---|---|---|")
for r in sorted(rows): print("| %d | %d | `` %s `` | %d | %d | %s | `%s` |" % r)
print(f"\nTotal: {len(rows)} files, {sum(r[4] for r in rows)} leaves.")
