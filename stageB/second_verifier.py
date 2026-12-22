"""second_verifier.py -- a second exact verifier, written from scratch by the adversarial reviewer (a separate agent that
had only the proof text and the format description). It shares no code with verify_cells.py and works differently: the coefficients
of the quadratic form R are read off from exact evaluations at the points e_i and e_i + e_j. Optional: needs networkx.
usage: second_verifier.py cert.jsonl.xz [...]   (any violated condition raises an AssertionError)"""
if not __debug__: raise SystemExit("do not run with -O: the checks are assertions")
import sys, json, lzma, itertools, time, os
from fractions import Fraction as Fr
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
def strict(o):
    if isinstance(o,dict): [strict(x) for x in o.values()]
    elif isinstance(o,list): [strict(x) for x in o]
    elif isinstance(o,str): pass
    else: assert type(o) is int, o
def run(fn):
    L=[json.loads(l) for l in lzma.open(fn,'rt')]; strict(L)
    G=nx.from_graph6_bytes(L[0]['core'].encode()); k=len(G); E=list(G.edges())
    assert all(not(set(G[u])&set(G[v])) for u,v in E)
    A=[{p[i]:0 for i in range(0)} or p for p in GraphMatcher(G,G).isomorphisms_iter()]
    root=[tuple(g) for g in L[0]['root']]
    for i in range(k): assert root[i]==tuple(1 if j==i else 0 for j in range(k))
    sym=[]; ninds=0
    for g in root[k:]:
        assert len(g)==k
        neg=[i for i in range(k) if g[i]==-3]
        if neg and all(x in(2,-3) for x in g):
            assert G.subgraph(neg).number_of_edges()==0; ninds+=1
        else:
            a=[i for i in range(k) if g[i]==1]; b=[i for i in range(k) if g[i]==-1]
            assert len(a)==len(b)==1 and sum(map(abs,g))==2; sym.append((a[0],b[0]))
    order=[]
    for a,b in sym:
        if not order or order[-1]!=a: assert a not in order; order.append(a)
    for a,b in sym:
        pre=order[:order.index(a)]
        assert any(all(p[x]==x for x in pre) and p[a]==b for p in A)
    nodes={}
    for r in L[1:]:
        assert r['p'] not in nodes; nodes[r['p']]=r
    pts=[(i,) for i in range(k)]+list(itertools.combinations(range(k),2))
    used=set(); nl=0
    def ev(form,pt): return sum(form[i] for i in pt)
    def walk(p,F):
        nonlocal nl
        r=nodes[p]; used.add(p)
        if 'h' in r:
            assert 'D' not in r and len(r['h'])==k
            walk(p+'0',F+[tuple(r['h'])]); walk(p+'1',F+[tuple(-x for x in r['h'])]); return
        nl+=1; D=r['D']; assert D>0
        lam=[Fr(4*s[2],D) for s in r['s']]; assert sum(lam)==1 and min(lam)>=0
        strat=[]
        for s in r['s']:
            T,q=s[0],s[1]
            if T==-1: strat.append([[Fr(int(i==j),2) for j in range(k)] for i in range(k)]); continue
            assert 0<=T<2**k and 0<=q<k; S=[i for i in range(k) if T//2**i%2]; assert q not in S
            for cert,tgt in ((s[3],[1-2*(i in S) for i in range(k)]),(s[4],[2*(i in S or i==q)-1 for i in range(k)])):
                d=cert[0]; assert d>0; tot=[Fr(x) for x in tgt]
                for a,m in cert[1:]:
                    assert m>=0 and a>=0
                    tot=[x-Fr(m,d)*y for x,y in zip(tot,F[a])]
                assert min(tot)>=0
            f=[[Fr(int(i==j and i in S)) for j in range(k)] for i in range(k)]
            f[q]=[Fr(1,2)-int(i in S) for i in range(k)]
            strat.append(f)
        # integer evaluation: multiply by 4D
        fs=[[[int(2*x) for x in row] for row in f] for f in strat]
        def R4D50(pt):   # 200*D*R(w)
            s=len(pt); val=4*D*s*s
            for (st,f) in zip(r['s'],fs):
                v=[sum(row[i] for i in pt) for row in f]
                val-=50*4*st[2]*sum(v[a]*v[b] for a,b in E)      # 200*D*(4n/D)*Q, Q=sum/4
            for a,b,c in r['c']:
                assert c>=0 and a>=0 and b>=0; val-=200*c*ev(F[a],pt)*ev(F[b],pt)
            for q in r['q']:
                assert q[0]>=0 and len(q)==k+1; val-=200*q[0]*ev(q[1:],pt)**2
            return val
        sq=[R4D50((i,)) for i in range(k)]; assert min(sq)>=0
        for i,j in itertools.combinations(range(k),2): assert R4D50((i,j))-sq[i]-sq[j]>=0
    walk('',root); assert used==set(nodes)
    return L[0]['core'],k,nl,len(A),ninds,len(sym)
from multiprocessing import Pool
def job(fn):
    t=time.time(); return (os.path.basename(fn),'core,k,leaves,|Aut|,indep forms,sym forms =',run(fn),'%.1fs'%(time.time()-t))
if __name__=='__main__':
    sys.setrecursionlimit(10000)
    with Pool() as P:
        for r in P.imap_unordered(job,sys.argv[1:]): print('ACCEPT',*r,flush=True)
    print('SECOND VERIFIER: ALL',len(sys.argv)-1,'ACCEPTED')
