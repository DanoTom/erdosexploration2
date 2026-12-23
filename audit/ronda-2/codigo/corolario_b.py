#!/usr/bin/env python3
"""Auditor. (1) grafos de Lefttosolve/LPR (Gamma_i en Z_{3i-1} + 8 exteriores) = Vega de BMM, para i=2..30, con el mapa escrito en la demostracion del Corolario B;
(2) Gamma_i y Vega cumplen D4? (LPR lo afirma) para i chicos; (3) Upsilon_i se incrusta en Upsilon_{i+1} menos un vertice interior;
(4) hay homomorfismo de Upsilon_2 o Upsilon_3 en Upsilon_j - x? (alcance del antecedente LAWCG/tesis). Solo biblioteca estandar."""
import itertools, sys, time
def bmm(i):
    """BMM seccion 2: r_j b_k (j<=k), b_j g_k (j<=k), g_j r_k (j<k)."""
    V = [("r", j) for j in range(i)]+[("b", j) for j in range(i)]+[("g", j) for j in range(i-1)]+[(s, c) for s in "XY" for c in "rbg"]+["x", "y"]; E = set()
    e = lambda a, b: E.add(frozenset((a, b)))
    for j in range(i):
        for k in range(i):
            if j <= k: e(("r", j), ("b", k))
            if k < i-1 and j <= k: e(("b", j), ("g", k))
            if j < i-1 and j < k: e(("g", j), ("r", k))
    for v in V[:3*i-1]: e(v, ("X", v[0])); e(v, ("Y", v[0]))
    for c, d in itertools.permutations("rbg", 2): e(("X", c), ("Y", d))
    for c in "rbg": e("x", ("X", c)); e("y", ("Y", c))
    e("x", "y"); return V, E
def lpr(i):
    n = 3*i-1; V = list(range(n))+list("avcubwxy"); E = set(); e = lambda a, b: E.add(frozenset((a, b)))
    for p, q in itertools.combinations(range(n), 2):
        if i <= q-p <= 2*i-1: e(p, q)
    for p, q in zip("avcubw", "vcubwa"): e(p, q)
    for t in "abc": e("x", t)
    for t in "uvw": e("y", t)
    e("x", "y")
    for p in range(n):
        for t in ("au", "bv", "cw")[p//i]: e(p, t)
    return V, E
def mapa(i):
    m = {}
    for j in range(i): m[j] = ("r", j); m[i+j] = ("b", j)
    for j in range(i-1): m[2*i+j] = ("g", j)
    m.update(a=("X", "r"), b=("X", "b"), c=("X", "g"), u=("Y", "r"), v=("Y", "b"), w=("Y", "g"), x="x", y="y"); return m
def tri(V, E): N = {v: {u for u in V if frozenset((u, v)) in E} for v in V}; return any(N[a] & N[b] for a, b in map(tuple, E)), N
for i in range(2, 31):
    (V, E), (W, F) = lpr(i), bmm(i); m = mapa(i); assert {frozenset(m[t] for t in e) for e in E} == F and len(set(m.values())) == len(V) == len(W)
    assert not tri(W, F)[0]
    ii = {p: p+p//i for p in range(3*i-1)}; V2, E2 = lpr(i+1); im = {**ii, **{c: c for c in "avcubwxy"}}
    img = set(im.values()); assert len(img) == len(V); assert all((frozenset((a, b)) in E) == (frozenset((im[a], im[b])) in E2) for a, b in itertools.combinations(V, 2))
    falta = set(range(3*i+2))-img
    if i in (2, 3, 28, 30): print("i=%d: LPR = BMM con el mapa del borrador; sin triangulos; Upsilon_%d inducido en Upsilon_%d sin los interiores %s" % (i, i, i+1, sorted(falta)))
def maximal(V, E): _, N = tri(V, E); return all(frozenset((a, b)) in E or N[a] & N[b] for a, b in itertools.combinations(V, 2))
print("maximales sin triangulos (i=2..8):", all(maximal(*bmm(i)) for i in range(2, 9)))
def D(V, E, m):
    """Dm: toda sucesion de 3m vertices tiene un vecino comun a m+1 entradas. Contraejemplo = multiconjunto con todos los y contando <= m. Busqueda exhaustiva con poda."""
    N = tri(V, E)[1]; V = list(V)
    def rec(k, cnt, q):
        if q == 0: return True
        for j in range(k, len(V)):
            c = dict(cnt); ok = True
            for y in N[V[j]]:
                c[y] = c.get(y, 0)+1
                if c[y] > m: ok = False; break
            if ok and rec(j, c, q-1): return True
        return False
    return not rec(0, {}, 3*m)
for i in (2, 3):
    t = time.time(); print("Upsilon_%d cumple D1, D2, D3:" % i, [D(*bmm(i), m) for m in ((1, 2, 3) if i == 2 else (1, 2))], "%.0fs" % (time.time()-t), flush=True)
def hom(A, B):
    (V, E), (W, F) = A, B; NA, NB = tri(V, E)[1], tri(W, F)[1]; V = sorted(V, key=lambda v: -len(NA[v])); t0 = time.time()
    def rec(dom, asg):
        if len(asg) == len(V): return asg
        if time.time()-t0 > 12: raise TimeoutError
        v = min((v for v in V if v not in asg), key=lambda v: (len(dom[v]), -len(NA[v])))
        for z in dom[v]:
            d = dict(dom); ok = True
            for u in NA[v]:
                if u not in asg:
                    d[u] = d[u] & NB[z]
                    if not d[u]: ok = False; break
            if ok:
                r = rec(d, {**asg, v: z})
                if r: return r
        return None
    try: return "si" if rec({v: set(W) for v in V}, {}) else "NO"
    except TimeoutError: return "sin decidir (12 s)"
def menos(G, *S): return [v for v in G[0] if v not in S], {e for e in G[1] if not e & set(S)}
print("control: Upsilon_2 -> Upsilon_3 - r_0:", hom(bmm(2), menos(bmm(3), ("r", 0))))
for j in (2, 3, 4): print("Upsilon_2 -> Upsilon_%d - x: %s" % (j, hom(bmm(2), menos(bmm(j), "x"))), flush=True)
