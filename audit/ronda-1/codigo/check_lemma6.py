#!/usr/bin/env python3
"""Auditor: Lema 6 de punta a punta. Sortea pesos w, los simetriza como en el paso 2 del lema, baja por el arbol
y comprueba sobre los PESOS ORIGINALES (enteros, exacto) que alguna estrategia de la hoja es una mitad valida de costo <= s^2/50.
Uso: check_lemma6.py archivo.xz muestras semilla"""
import random, sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import auditor_verifier as V
rnd = random.Random(int(sys.argv[3]))
it = V.load(sys.argv[1]); H = next(it); k, adj = V.graph6(H["core"]); root = H["root"]
split, leaf = {}, {}
for o in it: (split if "h" in o else leaf)[o["p"]] = o
auts = V.automorphisms(k, adj)
rep = []
for g in root[k:]:
    if sorted(g) == [-1]+[0]*(k-2)+[1] and g.index(1) not in rep: rep.append(g.index(1))
dot = lambda g, w: sum(x*y for x, y in zip(g, w))
c5 = []
def ext(p):
    if len(p) == 5:
        if adj[p[4]] >> p[0] & 1 and all(not adj[p[i]] >> p[(i+2) % 5] & 1 for i in range(5)): c5.append(tuple(p))
        return
    for v in range(k):
        if v not in p and adj[p[-1]] >> v & 1: ext(p+[v])
for v in range(k): ext([v])
used = skip = ties = 0; hit = set(); worst = 0.0
for _ in range(int(sys.argv[2])):
    m = rnd.random()
    if m < .5: w = [rnd.randint(1, 40) for _ in range(k)]
    else:
        w = [rnd.randint(0, 6) for _ in range(k)]
        for _ in range(rnd.randint(1, 3)):
            z = rnd.randint(5, 40)
            for x in rnd.choice(c5): w[x] += z
    s = sum(w)
    if any(dot(g, w) < 0 for g in root[k:] if -3 in g) : skip += 1; continue
    w0, tot = w, tuple(range(k)); G = auts
    for a in rep:
        pi = max(G, key=lambda q: w[q[a]]); w = [w[pi[v]] for v in range(k)]; tot = tuple(tot[pi[v]] for v in range(k))
        G = [q for q in G if q[a] == a]
    if any(dot(g, w) < 0 for g in root if -3 in g): skip += 1; continue
    assert all(dot(g, w) >= 0 for g in root), "la simetrizacion no cae en la celda raiz"
    p = ""
    while p in split:
        x = dot(split[p]["h"], w); ties += x == 0
        p += rnd.choice("01") if x == 0 else ("0" if x > 0 else "1")
    L = leaf[p]; hit.add(p); best = None; av = 0
    for S in L["s"]:
        T, q, n = S[:3]
        if T == -1: f2 = w[:]                       # 2f
        else:
            f2 = [2*w[i] if T >> i & 1 else 0 for i in range(k)]; f2[q] = s - sum(f2)
        assert sum(f2) == s and all(0 <= f2[i] <= 2*w[i] for i in range(k)), "no es una mitad"
        orig = [0]*k
        for v in range(k): orig[tot[v]] = f2[v]      # de vuelta a los pesos originales
        assert all(orig[i] <= 2*w0[i] for i in range(k))
        c4 = sum(orig[i]*orig[j] for i in range(k) for j in range(i) if adj[i] >> j & 1)
        av += n*c4; best = c4 if best is None else min(best, c4)
    assert 50*best <= 4*s*s and 50*4*av <= 4*s*s*L["D"], "FALLA: ninguna mitad rala"
    used += 1; worst = max(worst, best/4/s/s)
print("OK %s usados=%d (Lema 4: %d) hojas distintas=%d de %d empates=%d peor costo=%.6f" % (H["core"], used, skip, len(hit), len(leaf), ties, worst))
