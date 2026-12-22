"""Block-level cyclic covers of the Vega graph (all i). Variables: a,b,c,u,v,w,x,y,R,T,U,(e_in)."""
import itertools, numpy as np
N=['a','b','c','u','v','w','x','y','R','T','U']; ix={n:i for i,n in enumerate(N)}
OE=set()
for p,q in ['av','aw','bu','bw','cu','cv','xa','xb','xc','yu','yv','yw','xy']: OE|={(p,q),(q,p)}
adjI={'a':'R','u':'R','b':'T','v':'T','c':'U','w':'U'}
J=[['a','u'],['b','v'],['c','w']]
def seqs(k):
    """ordered contents of junction k (0: T|U, 1: U|R, 2: R|T); all pairs non-adjacent"""
    P=J[k]+['x','y']; out=[]
    for r in range(0,4):
        for s in itertools.permutations(P,r):
            if all((p,q) not in OE for p,q in itertools.combinations(s,2)): out.append(s)
    return out
def far(s1,s2):
    """minimal set of far pairs (p in s1,q in s2), monotone: G nondecreasing, contains all edges"""
    res=[];g=len(s2)
    cuts=[]
    for p in reversed(s1):
        for j,q in enumerate(s2):
            if (p,q) in OE: g=min(g,j);break
        cuts.append(g)
    cuts.reverse()
    return [(p,q) for p,c in zip(s1,cuts) for q in s2[c:]]
def covers():
    best={}
    S=[seqs(k) for k in range(3)]
    for s0 in S[0]:
        for s1 in S[1]:
            if set(s0)&set(s1): continue
            f01=far(s0,s1)
            for s2 in S[2]:
                if set(s2)&(set(s0)|set(s1)): continue
                f=f01+far(s1,s2)+far(s2,s0)
                used=frozenset(s0+s1+s2)
                key=(used,tuple(s0 and sorted(s0)),tuple(sorted(s1)),tuple(sorted(s2)))
                e=frozenset(frozenset(t) for t in f)
                best.setdefault((used,frozenset([(z,k) for k,s in enumerate((s0,s1,s2)) for z in s])),set()).add(e)
    out=[]
    for (used,pos),es in best.items():
        m=[e for e in es if not any(o<e for o in es)]
        for e in m: out.append((used,pos,e))
    return out
if __name__=="__main__":
    C=covers(); print(len(C)); 
    full=[c for c in C if len(c[0])==6 and not c[0]&{'x','y'}]
    for used,pos,e in full: print(sorted(pos),sorted(''.join(sorted(t)) for t in e if tuple(t) not in OE))
