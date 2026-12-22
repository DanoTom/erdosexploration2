#!/usr/bin/env python3
"""translate.py model.txt lift.txt cells.txt path old.jsonl.xz new.jsonl.xz -- exact translation of a certificate found by vegasearch
(edge weights e, partial-cost codes, conditional triples) into the format with mean degrees. NOT trusted: ../verify_vega.py checks the result."""
import sys, lzma, json
from math import gcd
from exactify_lift import Ex
from exactify_vega import Ex as Old
OE=Old(sys.argv[1]); E=Ex(sys.argv[2]); K,n=E.k,E.kb; P=E.P
RI={tuple(f):i for i,f in enumerate(E.root)}; pad=lambda f:list(f)+[0]*(K-n); NR=len(E.root); OR=len(OE.root)
MAP=[RI[tuple(pad(f))] for f in OE.root]; ix=lambda a: MAP[a] if a<OR else NR+a-OR
def deg(p,u):
    q=E.pid[p,u]; return n+2*q+(P[q][1]==p)
def gap(p,u): f=[0]*K; f[u]=1; f[deg(p,u)]=-1; return RI[tuple(f)]          # w_u - z_{p->u}
def pr(t): return [t[0]]+[[ix(a),m] for a,m in t[1:]]
MEAN={}
for i,h in enumerate(OE.H[6:60]):
    piv=n-6+(i//9); f=[0]*K                                                   # block 8 + i//9
    for t,(a,b) in enumerate(OE.mon):
        if h[t]: assert piv in (a,b); f[b if a==piv else a]+=h[t]
    for q,c in enumerate(h[OE.NQ:]):
        if c: assert piv in P[q]; f[n+2*q+P[q].index(piv)]+=c
    g=0
    for x in f: g=gcd(g,x)
    MEAN[6+i]=(piv,RI[tuple(x//g for x in f)],g)
def leaf(L,G):
    out={"D":L["D"],"s":[],"o":[],"h":{},"c":{},"d":[],"q":[]}
    def c(a,b,v): k=(min(a,b),max(a,b)); out["c"][k]=out["c"].get(k,0)+v
    def h(i,v): out["h"][i]=out["h"].get(i,0)+v
    for t in L.get("s",[]):
        T,p,code,m=t[:4]
        if T<0: out["s"].append([-1,-1,m]); continue
        out["s"].append([T,p,m,pr(t[4]),pr(t[5])]); In=[T>>i&1 for i in range(n)]
        rem=pad([1-2*a for a in In]); over=pad([2*(a or i==p)-1 for i,a in enumerate(In)]); mid=pad([1-2*a-(i==p) for i,a in enumerate(In)])
        for side in (0,1):
            q=next((q for q in range(6) if P[q][side]==p),None)
            if q is None or not In[P[q][1-side]]: continue
            u=P[q][1-side]; d=code>>(2*side)&3
            if d==0: out["d"].append([rem,pr(t[4]),gap(p,u),2*m])
            if d==1: out["d"].append([over,pr(t[5]),deg(p,u),2*m])
            if d==2: out["d"].append([[-x for x in mid],pr(t[6]),deg(p,u),2*m])
            if d==3: out["d"].append([mid,pr(t[6]),gap(p,u),2*m])
    for t in L.get("o",[]): out["o"].append([t[0],t[1],t[2],pr(t[3])])
    for t in L.get("m",[]):
        j,k,q1,q2,s1,s2,m=t[:7]; A,B=P[3*j+k]; D=P[3*j+(k+1)%3][1]; f=[0]*K; f[D]=q1; f[A]=-q2; g=[0]*K; g[D]=s1; g[B]=-s2
        h(14+3*j+k,m*q2*s2); out["d"]+=[[f,pr(t[7]),gap(D,B),m*s2],[g,pr(t[8]),gap(D,A),m*q2]]
    for i,m in L.get("h",[]):
        if i<6: c(P[i][0],gap(*P[i]),m)
        elif i>=60: h(i-60,m)
        else: a,b,g=MEAN[i]; c(a,b,m*g)
    for a,b,m in L.get("c",[]): c(ix(a),ix(b),m)
    for t in L.get("q",[]): out["q"].append([t[0]]+pad(t[1:]))
    # both mean degrees count the same edges: move the coefficients with the relations 2..13
    acc=[0]*E.N
    def add(v,m):
        for i,x in enumerate(v):
            if x: acc[i]+=m*x
    for t in out["s"]: add(E.strat(t[0],t[1]),t[2])
    for t in out["o"]: add(E.order(t[0],t[1]),t[2])
    for (a,b),m in out["c"].items(): add(E.quad(G[a],G[b]),50*m)
    for f,_,b,m in out["d"]: add(E.quad(f,G[b]),50*m)
    for i,m in out["h"].items(): add(E.H[i],50*m)
    for t in out["q"]: add(E.quad(t[1:],t[1:]),50*t[0])
    mul=1; mv=[]
    for q,(a,b) in enumerate(P):
        x,y=acc[E.pos[a,n+2*q]],acc[E.pos[b,n+2*q+1]]
        if x>0: mv.append((3+2*q,x)); mul=mul if x%50==0 else 5
        elif y>0: mv.append((2+2*q,y)); mul=mul if y%50==0 else 5
    if mul>1:
        out["D"]*=mul
        for t in out["s"]+out["o"]: t[2]*=mul
        for t in out["d"]: t[3]*=mul
        for t in out["q"]: t[0]*=mul
        for w in ("c","h"): out[w]={k:v*mul for k,v in out[w].items()}
    for i,x in mv: assert x*mul%50==0; h(i,x*mul//50)
    out["c"]=[[a,b,v] for (a,b),v in out["c"].items() if v]; out["h"]=[[i,v] for i,v in sorted(out["h"].items()) if v]
    return {a:b for a,b in out.items() if b or a=="D"}
def main():
    path,hs=next(l.strip().split(":") for l in open(sys.argv[3]) if l.startswith(sys.argv[4]+":")); sp={}
    for d,x in enumerate(hs.split(";") if path else []): sp[path[:d]]=pad([int(v) for v in x.split(",")])
    N=0
    with lzma.open(sys.argv[5],"rt") as f, lzma.open(sys.argv[6],"wt",preset=6) as o:
        for l in f:
            r=json.loads(l); p=r["p"]
            if "D" not in r: r["h"]=sp[p]=pad(r["h"]); o.write(json.dumps(r,separators=(",",":"))+"\n"); continue
            G=list(E.root)
            for j,ch in enumerate(p): G.append(sp[p[:j]] if ch=="0" else [-x for x in sp[p[:j]]])
            o.write(json.dumps({"p":p,**leaf(r,G)},separators=(",",":"))+"\n"); N+=1
    print("translated",path,N,"leaves")
main()
