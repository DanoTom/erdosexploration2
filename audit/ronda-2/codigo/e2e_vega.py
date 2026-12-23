#!/usr/bin/env python3
"""Auditor: prueba de punta a punta de la seccion 10. Toma palabras con pesos enteros al azar con alpha < 2/5, recorre el argumento tal como esta escrito
(Lema 10, Lema 15, Lemas 11-12, arbol, Lemas 13-14) y termina comprobando en el GRAFO REAL que la mitad obtenida cuesta <= s^2/50. Todo exacto.
Uso: python3 -I e2e_vega.py carpeta semilla segundos [i_vega o 0]"""
import collections, itertools, os, random, sys, time
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import auditor_vega as V
folder, seed, secs = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]); ivega = int(sys.argv[4]) if len(sys.argv) > 4 else 0
rnd = random.Random(seed); root, top = V.cabeza(folder); PARTS = {}
def nodo(p):
    if p in top: return {"p": p, "h": top[p]}
    q = p
    while q not in PARTS:
        f = os.path.join(folder, "part-%s.jsonl.xz" % q)
        if os.path.exists(f): PARTS[q] = {r["p"]: r for r in V.leer(f)}; break
        q = q[:-1]
    return PARTS[q][p]
OUTIND = [O for n in range(9) for O in itertools.combinations(range(8), n) if not any(V.outer_adj(a, b) for a in O for b in O)]
def alpha(word, mu, out):
    best = {}
    for libres in range(8):
        st = {0: 0}
        for t, m in zip(word, mu):
            if libres >> t & 1:
                for s, v in list(st.items()):
                    if not s >> ((t+2) % 3) & 1:
                        n = s | 1 << t
                        if st.get(n, -1) < v+m: st[n] = v+m
        best[libres] = max(st.values())
    return max(sum(out[o] for o in O)+best[7 & ~sum({1 << (o % 3) for o in O if o < 6})] for O in OUTIND)
def adjG(word):
    n = len(word)
    def a(u, v):                          # 0..7 exteriores, 8+p interiores
        if u > v: u, v = v, u
        if v < 8: return V.outer_adj(u, v)
        if u < 8: return u < 6 and u % 3 == word[v-8]
        return V.inner_adj(u-8, word[u-8], v-8, word[v-8])
    return [[u != v and a(u, v) for v in range(8+n)] for u in range(8+n)]
def costo(A, f): return sum(f[u]*f[v] for u in range(len(f)) if f[u] for v in range(u) if f[v] and A[u][v])
def normal(word, mu):                     # Lema 10; la suma de letras es par
    M = sum(mu); c = 0; W, m, part = [], [], []
    for t, x in zip(word, mu):
        a = min(x, max(0, M//2-c)); c += x
        if a: W.append(t); m.append(a); part.append(0)
        if x-a or not a: W.append(t); m.append(x-a); part.append(1 if c > M//2 or (c == M//2 and M and not x-a and part and part[-1] == 1) else 0)
    L = [[(t, x) for t, x, p in zip(W, m, part) if p == j] for j in (0, 1)]
    for j in (0, 1):
        for t in range(3):
            if not any(a == t for a, _ in L[j]) or rnd.random() < .2: L[j].insert(rnd.randrange(len(L[j])+1), (t, 0))
    assert sum(x for _, x in L[0]) == sum(x for _, x in L[1]) == M//2; return L
def aplica(g, L, out):                    # Lema 15: pesos nuevos w'_{g(B)} = w_B
    pi = [g[k] % 3 for k in range(3)]; odd = g[8] % 2; M = [[(pi[t], x) for t, x in L[j]] for j in (0, 1)]
    if odd: M = [M[1][::-1], M[0][::-1]]
    o2 = [0]*8
    for i in range(8): o2[g[i]] = out[i]
    return M, o2
def bloques(L, out):
    w = list(out)+[0]*6
    for j in (0, 1):
        for t, x in L[j]: w[V.bid(t, j)] += x
    return w
def omega(L, out):
    w = bloques(L, out); word = [(t, j, x) for j in (0, 1) for t, x in L[j]]; om = [Fr(x) for x in w]+[Fr(0)]*12
    for (P, Q), i in V.Z.items():
        kp, jp = (P-8)//2, P % 2; kq, jq = (Q-8)//2, Q % 2; ps = [a for a, (t, j, _) in enumerate(word) if (t, j) == (kp, jp)]
        val = [sum(word[b][2] for b in range(len(word)) if (word[b][0], word[b][1]) == (kq, jq) and V.inner_adj(a, kp, b, kq)) for a in ps]
        om[i] = Fr(sum(word[a][2]*v for a, v in zip(ps, val)), w[P]) if w[P] else Fr(sum(val), len(val))
    return om
dot = lambda g, om: sum(a*b for a, b in zip(g, om) if a)
def q200(R, om): return sum(c*om[i]*om[j] for (i, j), c in zip(((i, j) for i in range(26) for j in range(i, 26)), R) if c)
def gen(alto):
    if ivega: word = [t % 3 for t in range(3*ivega-1)]
    else: word = [rnd.randrange(3) for _ in range(rnd.randint(1, 11))]
    n = len(word)+8; B = 400; w = [0]*n
    for _ in range(B//8): w[rnd.randrange(n)] += 8
    al = alpha(word, w[8:], w[:8])
    for _ in range(400):                  # baja alpha moviendo peso
        if al*5 < 2*B and (rnd.random() < .15 or not alto): break
        a, b = rnd.randrange(n), rnd.randrange(n); d = rnd.choice((1, 2, 4, 8, 16))
        if w[a] < d or a == b: continue
        w[a] -= d; w[b] += d; x = alpha(word, w[8:], w[:8])
        if x <= al: al = x
        else: w[a] += d; w[b] -= d
    return (word, [2*x for x in w]) if al*5 < 2*B else None
cnt = collections.Counter(); hojas = collections.Counter(); peor = Fr(0); t0 = time.time(); orden = []; pares = []
for f in root[26:]:
    if not any(f[14:]) and sum(map(abs, f)) == 2: a, b = f.index(1), f.index(-1); pares.append((a, b)); orden += [a] if a not in orden else []
while time.time()-t0 < secs:
    g = gen(rnd.random() < .7)
    if not g: cnt["alpha>=2/5"] += 1; continue
    word, w = g; s = sum(w); L = normal(word, w[8:]); out = w[:8]
    gr = V.GAMMA                          # paso 2 del Lema 16
    for a in orden:
        bw = bloques(L, out); gm = max(gr, key=lambda h: bw[h[a]]); inv = tuple(gm.index(i) for i in range(14)); L, out = aplica(inv, L, out)
        assert bloques(L, out) == [bw[gm[b]] for b in range(14)]; gr = [h for h in gr if h[a] == a]
    W = [t for j in (0, 1) for t, _ in L[j]]; mu = out+[x for j in (0, 1) for _, x in L[j]]; assert sum(mu) == s and alpha(W, mu[8:], out)*5 < 2*s
    om = omega(L, out); assert sum(om[:14]) == s; A = adjG(W); G = [list(f) for f in root]; assert all(dot(f, om) >= 0 for f in root), "forma raiz negativa"
    assert all(q200(R, om) >= 0 for R in V.RELQ), "relacion cuadratica negativa"
    p = ""
    while True:
        r = nodo(p)
        if "D" in r: break
        v = dot(r["h"], om); b = 0 if v > 0 or (v == 0 and rnd.random() < .5) else 1; cnt["empates"] += v == 0; p += "01"[b]
    hojas[p] += 1; blk = list(range(8))+[V.bid(t, j) for j in (0, 1) for t, _ in L[j]]; best = None
    for t in r.get("s", []):
        if t[0] == -1: C = q200(V.STAR, om)/200; f = [Fr(x, 2) for x in mu]
        else:
            T = [b for b in range(14) if t[0] >> b & 1]; P = t[1]; rr = Fr(s, 2)-sum(om[b] for b in T); assert 0 <= rr <= om[P], "mitad invalida"
            C = q200(V.q200_TP(T, P), om)/200; f = [Fr(x) if b in T else (rr*x/om[P] if b == P and x else Fr(0)) for x, b in zip(mu, blk)]
        assert sum(f) == Fr(s, 2) and all(0 <= a <= b for a, b in zip(f, mu)); c = costo(A, f); assert c == C, "la formula no es el costo real"
        best = (c, "bloques") if best is None or c < best[0] else best
    for t in r.get("o", []):
        O = [b for b in range(14) if t[0] >> b & 1]; C = q200(V.q200_arco(O, t[1]), om)/200
        if C*50 > s*s: cnt["arco no aplica"] += 1; continue
        h = Fr(s, 2)-sum(om[b] for b in O); vs = [u for b in t[1] for u in range(len(mu)) if blk[u] == b]; m = sum(mu[u] for u in vs); assert 0 < h <= m
        cuts = [0]
        for u in vs: cuts.append(cuts[-1]+mu[u])
        mejor = None
        for x in {Fr(c) for c in cuts}|{(c-h) % m for c in cuts}:
            f = [Fr(mu[u]) if blk[u] in O else Fr(0) for u in range(len(mu))]
            for a, u in enumerate(vs):
                for sh in (0, m): f[u] += max(Fr(0), min(x+h, cuts[a+1]+sh)-max(x, cuts[a]+sh))
            assert sum(f) == Fr(s, 2) and all(0 <= a <= b for a, b in zip(f, mu)); c = costo(A, f); mejor = c if mejor is None or c < mejor else mejor
        assert mejor*50 <= s*s, "Lema 14 falla"; cnt["arco ok"] += 1; best = (mejor, "arco") if best is None or mejor < best[0] else best
    assert best and best[0]*50 <= s*s, "ninguna mitad sirve"; cnt["ok por "+best[1]] += 1; peor = max(peor, best[0]/s**2)
print("semilla", seed, "i =", ivega or "palabras al azar", dict(cnt), "hojas distintas", len(hojas), "peor costo/s^2 = %.6f" % float(peor))
