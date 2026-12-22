#!/usr/bin/env python3
"""Auditor. Compara el grafo de 13 vertices del paso Erdos128.erdos_128.R2.H2.R2.H2.R1.H1 (lefttosolve.com, probado 12-dic-2026)
con el nucleo k13_a0413d10 (Upsilon_2) del borrador, y mira que nucleos del borrador son homomorfos a el.
Uso: vega_lts.py carpeta_de_certificados"""
import contextlib, io, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
with contextlib.redirect_stdout(io.StringIO()): import coverage as C
V = C.V; E = set()
def e(x, y): E.add(frozenset((x, y)))
b = lambda t: 5+t
for p in range(5):
    for q in range(5):
        if (q-p) % 5 in (2, 3): e(p, q)
for t in range(6):
    for p in ((0, 1), (2, 3), (4,))[t % 3]: e(p, b(t))
    e(b(t), b((t+1) % 6)); e(b(6) if t % 2 == 0 else b(7), b(t))
e(b(6), b(7)); A = [0]*13
for x in E:
    u, v = x; A[u] |= 1 << v; A[v] |= 1 << u
assert all(not A[u] & A[v] for u in range(13) for v in range(13) if A[u] >> v & 1), "tiene triangulos"
for I in ((0, 2, 4, 7), (1, 3, 5, 6)): assert all(not A[b(i)] >> b(j) & 1 for i in I for j in I)
k, B = V.graph6("L?`DAboU`w@{hS")
f = C.hom(13, A, 13, B, True); print("aristas:", len(E), " isomorfismo con k13_a0413d10 (Upsilon_2):", f)
assert f and len(set(f.values())) == 13 and all((A[u] >> v & 1) == (B[f[u]] >> f[v] & 1) for u in range(13) for v in range(13))
quedan = []
for k, g, known, cl, nu, why, fn in C.rows:
    if k > 13: continue
    n, G = V.graph6(g); h = C.hom(n, G, 13, A)
    if h: assert all(A[h[u]] >> h[v] & 1 for u in range(n) for v in range(n) if G[u] >> v & 1)
    if h: print("%2d %-16s %-24s -> Upsilon_2 por %s" % (k, g, fn, [h[v] for v in range(n)]))
    if not (known or cl or nu or h): quedan.append((k, fn))
print("sin antecedente despues de sumar Upsilon_2:", len(quedan), "=", sum(k == 12 for k, _ in quedan), "de 12 +", sum(k == 13 for k, _ in quedan), "de 13")
for x in quedan: print("  ", *x)
