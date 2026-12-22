#!/usr/bin/env python3
"""enumerate_cores.py -- self-contained enumeration of all maximal triangle-free (mtf) graphs on
n <= N vertices and of the twin-free ones ("cores"). Standard library only; shares no code with
nauty/geng or mtf_filter.c, which produced the core lists used by the search.

Completeness (Lemma 5 of DRAFT_PROOF.md). Let G be mtf on n >= 2 vertices, v a vertex of minimum degree,
D = N(v), and let H be any mtf graph on V(G)-v containing G-v. Each edge xy of H missing from G has both ends
in D: x, y have a common neighbour z in G by maximality, and z != v would give the triangle xyz in H.
D is independent in G, so G-v = H - E(H[D]). Hence all mtf graphs on n vertices arise from the mtf graphs H on n-1
vertices by choosing D, deleting the edges of H inside D and joining a new vertex to D. Every candidate is tested
directly for being mtf, so nothing wrong is added either.

usage: enumerate_cores.py N      prints the counts; importable: cores(N) -> {n: [graph6, ...]}
"""
import sys
from itertools import combinations
from collections import defaultdict

OEIS_A216783 = {1:1,2:1,3:1,4:2,5:3,6:4,7:6,8:10,9:16,10:31,11:61,12:147,13:392,14:1274}

def invariant(A):
    n = len(A); c = [bin(a).count("1") for a in A]
    for _ in range(3):
        sig = [(c[v], tuple(sorted(c[u] for u in range(n) if A[v] >> u & 1))) for v in range(n)]
        c = [hash(s) for s in sig]           # hashes of integer tuples: deterministic
    return tuple(sorted(c)), c

def isomorphic(A, ca, B, cb):
    n = len(A); order = sorted(range(n), key=lambda v: (sum(1 for x in ca if x == ca[v]), ca[v])); img = {}
    def go(i, used):
        if i == n: return True
        v = order[i]
        for w in range(n):
            if used >> w & 1 or cb[w] != ca[v]: continue
            if all((A[v] >> u & 1) == (B[w] >> img[u] & 1) for u in order[:i]):
                img[v] = w
                if go(i + 1, used | 1 << w): return True
        return False
    return go(0, 0)

class Classes:
    """isomorphism classes; the invariant only sorts graphs into buckets, equality is decided by isomorphic()"""
    def __init__(s): s.b = defaultdict(list); s.reps = []
    def find(s, A):
        key, c = invariant(A)
        for B, cb, tag in s.b[key]:
            if isomorphic(A, c, B, cb): return tag
        return None
    def add(s, A, tag=True):
        if s.find(A) is not None: return False
        key, c = invariant(A); s.b[key].append((A, c, tag)); s.reps.append(A); return True

def is_mtf(A):
    n = len(A)
    for x in range(n):
        for y in range(x):
            adj = A[x] >> y & 1; common = A[x] & A[y]
            if bool(adj) == bool(common): return False   # adjacent with common nbr, or non-adjacent without
    return True

def extend(level):
    """all mtf graphs on n vertices from all mtf graphs on n-1 vertices"""
    out = Classes()
    for H in level:
        m = len(H)
        for d in range(1, (m + 1) // 2 + 1):             # minimum degree of a triangle-free graph is <= n/2
            for S in combinations(range(m), d):
                D = 0
                for x in S: D |= 1 << x
                A = [(a & ~D | 1 << m) if D >> x & 1 else a for x, a in enumerate(H)] 
                if any(not D >> x & 1 and not A[x] & D for x in range(m)): continue
                A.append(D)
                if min(bin(a).count("1") for a in A) == d and is_mtf(A): out.add(A)
    return out.reps

def twin_free(A): return len(set(A)) == len(A)

def g6(A):
    n = len(A); bits = "".join(str(A[j] >> i & 1) for j in range(n) for i in range(j)); bits += "0" * (-len(bits) % 6)
    return chr(63 + n) + "".join(chr(63 + int(bits[i:i+6], 2)) for i in range(0, len(bits), 6))

def from_g6(s):
    n = ord(s[0]) - 63; bits = "".join(format(ord(c) - 63, "06b") for c in s[1:]); A = [0] * n; t = 0
    for j in range(n):
        for i in range(j):
            if bits[t] == "1": A[i] |= 1 << j; A[j] |= 1 << i
            t += 1
    return A

def cores(N, verbose=False):
    level = [[0]]; res = {1: [g6([0])]}
    for n in range(2, N + 1):
        level = extend(level); res[n] = [g6(A) for A in level if twin_free(A)]
        assert len(level) == OEIS_A216783.get(n, len(level)), "count differs from OEIS A216783"
        if verbose: print(f"n={n}: {len(level)} mtf graphs (OEIS A216783 agrees), {len(res[n])} twin-free", flush=True)
    return res

if __name__ == "__main__":
    cores(int(sys.argv[1]), True)
