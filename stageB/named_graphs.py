#!/usr/bin/env python3
"""named_graphs.py -- the graphs named in DRAFT_PROOF.md, built from their definitions. Standard library only.
A graph is a list A of bit masks: bit u of A[v] is 1 when uv is an edge."""

def from_edges(V, E):
    ix = {v: i for i, v in enumerate(V)}; A = [0] * len(V)
    for u, v in E:
        assert u != v; A[ix[u]] |= 1 << ix[v]; A[ix[v]] |= 1 << ix[u]
    return A

def cycle5(): return from_edges(range(5), [(i, (i + 1) % 5) for i in range(5)])

def petersen():
    V = [(a, b) for a in range(5) for b in range(a + 1, 5)]
    return from_edges(V, [(p, q) for p in V for q in V if p < q and not set(p) & set(q)])

def clebsch():
    """vertices: the 16 vectors of F_2^4; x ~ y when x + y is one of 1000, 0100, 0010, 0001, 1111 (the folded 5-cube)"""
    S = (1, 2, 4, 8, 15)
    return from_edges(range(16), [(x, x ^ s) for x in range(16) for s in S if x < x ^ s])

def triangle_free(A): return all(not (A[u] & A[v]) for u in range(len(A)) for v in range(u) if A[u] >> v & 1)

def vega(i, drop=()):
    """Vega graph of index i >= 2 (Bispo, Mendonca, Mota, arXiv:2612.17292, Section 2), without the vertices in drop"""
    V = [("r", j) for j in range(i)] + [("b", j) for j in range(i)] + [("g", j) for j in range(i - 1)]; E = []
    for j in range(i):
        E += [(("r", j), ("b", k)) for k in range(i) if j <= k]
        E += [(("b", j), ("g", l)) for l in range(i - 1) if j <= l]
        E += [(("g", l), ("r", j)) for l in range(i - 1) if l < j]
    for c in "rbg":
        E += [((z, c), v) for z in "xy" for v in V if v[0] == c and len(v) == 2 and isinstance(v[1], int)]
        E += [(("x", c), ("y", d)) for d in "rbg" if d != c] + [("x", ("x", c)), ("y", ("y", c))]
    V += [(z, c) for z in "xy" for c in "rbg"] + ["x", "y"]; E.append(("x", "y"))
    return from_edges([v for v in V if v not in drop], [(u, v) for u, v in E if u not in drop and v not in drop])

R0 = ("r", 0)
NAMED = [("C5", cycle5()), ("Petersen", petersen()), ("Vega 2", vega(2)), ("Vega 2 - y", vega(2, ["y"])), ("Vega 2 - r0", vega(2, [R0])),
         ("Vega 2 - {y,r0}", vega(2, ["y", R0])), ("Clebsch", clebsch())]
