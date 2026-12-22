#!/usr/bin/env python3
"""resume.py -- turn an interrupted cellsearch output into a work directory for split_run.sh.
usage: resume.py partial.txt workdir   (writes workdir/top.txt with the finished cells and workdir/open.txt with the open ones)"""
import sys, os
lines = open(sys.argv[1]).read().split("\n"); W = sys.argv[2]; os.makedirs(W, exist_ok=True)
i = 0; head = []; recs = {}; order = []
while not lines[i][:2] in ("S ", "L ", "T ", "E "): head.append(lines[i]); i += 1
k = int(head[0].split()[2])
while i < len(lines):
    l = lines[i]
    if l.startswith("S "):
        a = l.split(); i += 1
        if len(a) == 3 and a[2].count(",") == k - 1 and i < len(lines): recs[a[1].replace("-", "")] = ([l], a[2]); order.append(a[1].replace("-", ""))
    elif l[:2] in ("L ", "T "):
        j = i
        while j < len(lines) and lines[j] != "e": j += 1
        if j < len(lines) - 1: p = l.split()[1].replace("-", ""); recs[p] = (lines[i:j + 1], None); order.append(p)
        i = j + 1
    elif l.startswith("E "): p = l.split()[1].replace("-", ""); recs[p] = ([l], None); order.append(p); i += 1
    else: i += 1
opened = [p + c for p, (r, h) in recs.items() if h for c in "01" if p + c not in recs]
leaves = sum(1 for r, h in recs.values() if h is None)
with open(os.path.join(W, "top.txt"), "w") as f:
    f.write("\n".join(head) + "\n")
    for p in order: f.write("\n".join(recs[p][0]) + "\n")
    f.write(f"END done=1 cells={len(recs)} leaves={leaves}\n")
with open(os.path.join(W, "open.txt"), "w") as f:
    for p in opened: f.write(p + ":" + ";".join(recs[p[:d]][1] for d in range(len(p))) + "\n")
print(f"{head[0].split()[1]}: finished cells {len(recs)}, leaves {leaves}, open cells {len(opened)}")
