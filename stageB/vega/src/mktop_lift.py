"""mktop_lift.py model cells outdir : header + splits above the open cells"""
import sys, lzma, json
from exactify_lift import Ex
E=Ex(sys.argv[1]); top={}
for l in open(sys.argv[2]):
    p,hs=l.strip().split(":")
    for d,h in enumerate(hs.split(";") if p else []):
        h=([int(x) for x in h.split(",")]+[0]*E.k)[:E.k]; assert top.setdefault(p[:d],h)==h
with lzma.open(sys.argv[3]+"/top.jsonl.xz","wt") as o:
    o.write(json.dumps({"root":E.root},separators=(",",":"))+"\n")
    for p in sorted(top,key=lambda q:(len(q),q)): o.write(json.dumps({"p":p,"h":top[p]},separators=(",",":"))+"\n")
print(len(top),"splits")
