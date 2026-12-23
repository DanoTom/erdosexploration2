#!/usr/bin/env python3
"""Verificador del auditor para el certificado de Vega (Proposicion 17). Escrito desde la seccion 10 del borrador y la descripcion del
formato, ANTES de leer verify_vega.py ni second_verifier_vega.py. Solo biblioteca estandar y enteros exactos.
Uso: python3 -I auditor_vega.py carpeta [procesos]     -> imprime VALIDO o el primer motivo de rechazo.
La tabla de relaciones entre bloques no se copia del texto: se deduce por fuerza bruta de las reglas (E1)-(E3) sobre una palabra concreta."""
import glob, itertools, json, lzma, os, sys
from math import gcd
from multiprocessing import Pool
class Mal(Exception): pass
def exige(c, m):
    if not c: raise Mal(m)
NV = 26
# ---- grafo de una palabra (partes explicitas) y relaciones entre bloques
OUT = 8                                   # 0,1,2 = A ; 3,4,5 = U ; 6 = x ; 7 = y
def outer_adj(a, b):
    if a > b: a, b = b, a
    if b < 6: return a < 3 <= b and a != b-3
    if b == 6: return a < 3
    return 3 <= a <= 6                    # y con U_0..U_2 y con x
def inner_adj(p, tp, q, tq):              # posiciones p, q y tipos
    if p > q: p, tp, q, tq = q, tq, p, tp
    return p != q and tq == (tp+1) % 3
def bid(k, j): return 8+2*k+j
def relaciones():
    w0 = [0, 1, 2, 2, 1, 0, 0, 1, 2]; word = [(t, 0) for t in w0]+[(t, 1) for t in w0]
    members = {b: [("o", b)] for b in range(8)}
    for b in range(8, 14): members[b] = []
    for p, (t, j) in enumerate(word): members[bid(t, j)].append(("i", p, t))
    def adj(u, v):
        if u[0] == "o" and v[0] == "o": return outer_adj(u[1], v[1])
        if u[0] == "i" and v[0] == "i": return inner_adj(u[1], u[2], v[1], v[2])
        if u[0] == "i": u, v = v, u
        return u[1] < 6 and u[1] % 3 == v[2]
    rel = [[None]*14 for _ in range(14)]
    for a in range(14):
        for b in range(14):
            vals = {adj(u, v) for u in members[a] for v in members[b] if u != v}
            rel[a][b] = "J" if vals == {True} else "P" if vals == {True, False} else "N"
    for a in range(14): exige(rel[a][a] == "N", "bloque no independiente")
    exige(sum(rel[a][b] == "P" for a in range(14) for b in range(a)) == 6, "pares parciales")
    return rel
REL = relaciones()
def touch(a, b): return REL[a][b] != "N"
Z = {}                                    # (P,Q) -> indice de z_{P->Q}
for j in range(2):
    for k in range(3):
        P, Q = bid(k, j), bid((k+1) % 3, j); i = 14+2*(3*j+k); exige(REL[P][Q] == "P", "par parcial"); Z[P, Q] = i; Z[Q, P] = i+1
exige(sorted(Z.values()) == list(range(14, 26)), "indices z")
S = [1]*14+[0]*12
def lin(d):
    v = [0]*NV
    for i, c in d: v[i] += c
    return v
def comb(*t):
    v = [0]*NV
    for c, f in t:
        for i in range(NV): v[i] += c*f[i]
    return v
def e(i): return lin([(i, 1)])
def norm(f):
    g = 0
    for c in f: g = gcd(g, c)
    exige(g > 0, "forma nula"); return tuple(c//g for c in f)
INNER = [(k, j) for k in range(3) for j in range(2)]
def familia_Z(k): return [(k, 3+k), (k, 7), (3+k, 6)]
def formas_L():
    F = {}
    for (P, Q), i in Z.items(): F[norm(lin([(Q, 1), (i, -1)]))] = "L1"
    d = lin([(bid(k, 1), 1) for k in range(3)]+[(bid(k, 0), -1) for k in range(3)])
    F[norm(d)] = "L3"; F[norm([-c for c in d])] = "L3"
    for k, j in INNER:
        P = bid(k, j)
        # L4: peso medio de los vecinos interiores de p
        nb = lin([(Q, 1) for Q in range(8, 14) if REL[P][Q] == "J"]+[(Z[P, Q], 1) for Q in range(8, 14) if REL[P][Q] == "P"])
        for z in familia_Z(k): F[norm(comb((2, S), (-5, nb), (-5, lin([(o, 1) for o in z]))))] = "L4"
        # L5: tipo k desde p en adelante, y tipo k+1 antes de p
        A = lin([(bid(k, i), 1) for i in range(2) if i > j]+[(bid((k+1) % 3, i), 1) for i in range(2) if i <= j]+[(Z[P, bid((k+1) % 3, j)], -1)])
        for z in familia_Z((k+2) % 3): F[norm(comb((4, S), (-5, e(P)), (-10, A), (-10, lin([(o, 1) for o in z]))))] = "L5"
        # L6: tipo k hasta p, y tipo k-1 despues de p
        B = lin([(bid(k, i), 1) for i in range(2) if i < j]+[(bid((k+2) % 3, i), 1) for i in range(2) if i >= j]+[(Z[P, bid((k+2) % 3, j)], -1)])
        for z in familia_Z((k+1) % 3): F[norm(comb((4, S), (-5, e(P)), (-10, B), (-10, lin([(o, 1) for o in z]))))] = "L6"
    return F
FL = formas_L()
def grupo():
    G = []
    for pi in itertools.permutations(range(3)):
        inv = sum(pi[a] > pi[b] for a in range(3) for b in range(a+1, 3)) % 2
        for ep in range(2):
            g = [0]*14
            for k in range(3):
                g[k] = pi[k]+3*ep; g[3+k] = pi[k]+3*(1-ep)
                for j in range(2): g[bid(k, j)] = bid(pi[k], j ^ inv)
            g[6], g[7] = (7, 6) if ep else (6, 7)
            exige(all(REL[a][b] == REL[g[a]][g[b]] for a in range(14) for b in range(14)), "no es automorfismo"); G.append(tuple(g))
    exige(len(set(G)) == 12 and all(tuple(a[b[i]] for i in range(14)) in G for a in G for b in G), "no es grupo"); return G
GAMMA = grupo()
def clase_raiz(root):
    exige(len(root) >= NV and all(root[i] == e(i) for i in range(NV)), "faltan las 26 formas unidad")
    orden, grupos = [], {}; cuenta = {}
    for f in root[NV:]:
        n = norm(f)
        if n in FL: cuenta[FL[n]] = cuenta.get(FL[n], 0)+1; continue
        if not any(n[14:]) and set(n[:14]) <= {2, -3}:
            I = [b for b in range(14) if n[b] == -3]
            exige(I and all(not touch(a, b) for a in I for b in I), "L2 con bloques que se tocan"); cuenta["L2"] = cuenta.get("L2", 0)+1; continue
        pos = [i for i in range(NV) if n[i] == 1]; neg = [i for i in range(NV) if n[i] == -1]
        exige(len(pos) == len(neg) == 1 and sum(map(abs, n)) == 2 and max(pos[0], neg[0]) < 14, "forma raiz no reconocida")
        A, B = pos[0], neg[0]; cuenta["sim"] = cuenta.get("sim", 0)+1
        if A not in orden: orden.append(A)
        pre = orden[:orden.index(A)]
        exige(any(g[A] == B and all(g[a] == a for a in pre) for g in GAMMA), "simetria injustificada")
    return cuenta
# ---- formas cuadraticas: lista de 351 enteros (i<=j)
IDX = [[0]*NV for _ in range(NV)]
for n, (i, j) in enumerate((i, j) for i in range(NV) for j in range(i, NV)): IDX[i][j] = IDX[j][i] = n
NQ = NV*(NV+1)//2
def addprod(R, c, f, g):
    if not c: return
    G = [(j, c*b) for j, b in enumerate(g) if b]
    for i, a in enumerate(f):
        if a:
            row = IDX[i]
            for j, b in G: R[row[j]] += a*b
def costo_dentro(T):                      # costo de tomar enteros los bloques de T, como lista de productos
    out = []
    for a, b in itertools.combinations(sorted(T), 2):
        if REL[a][b] == "J": out.append((a, b))
        elif REL[a][b] == "P":
            k = (a-8)//2; P, Q = (a, b) if (b-8)//2 == (k+1) % 3 else (b, a); out.append((P, Z[P, Q]))
    return out
def q200_star():
    R = [0]*NQ
    for i, j in costo_dentro(range(14)): R[IDX[i][j]] += 50
    return R
def q200_TP(T, P):
    R = [0]*NQ
    for i, j in costo_dentro(T): R[IDX[i][j]] += 200
    r2 = comb((1, S), (-2, lin([(b, 1) for b in T])))                                     # 2r
    nb = lin([(b, 1) for b in T if REL[b][P] == "J"]+[(Z[P, b], 1) for b in T if REL[b][P] == "P"])
    addprod(R, 100, r2, nb); return R
def q200_arco(O, B):
    R = [0]*NQ; m = lin([(b, 1) for b in B]); wO = lin([(b, 1) for b in O])
    addprod(R, 4, S, S); addprod(R, 12, m, S); addprod(R, -40, m, wO)
    q = len(B)
    for a in range(q):
        Ba = B[a]; R[IDX[Ba][Ba]] -= 20; pasados = []
        for t in range(1, q):
            D = B[(a+t) % q]
            if any(touch(D, x) for x in pasados) or REL[Ba][D] == "J": break
            if REL[Ba][D] == "P":
                if (D-8)//2 == ((Ba-8)//2+1) % 3: R[IDX[Ba][D]] -= 40; R[IDX[Ba][Z[Ba, D]]] += 40
                break
            R[IDX[Ba][D]] -= 40; pasados.append(D)
    return R
def relacion(i):
    R = [0]*NQ
    if i in (0, 1):
        t = lin([(bid(k, i), 1) for k in range(3)]); addprod(R, 1, t, t)
        for k in range(3): R[IDX[bid(k, i)][Z[bid(k, i), bid((k+1) % 3, i)]]] -= 4
    elif i < 14:
        n, ep = divmod(i-2, 2); j, k = divmod(n, 3); P, Q = bid(k, j), bid((k+1) % 3, j); sg = -1 if ep else 1
        R[IDX[P][Z[P, Q]]] += sg; R[IDX[Q][Z[Q, P]]] -= sg
    else:
        j, k = divmod(i-14, 3); A, B, D = bid(k, j), bid((k+1) % 3, j), bid((k+2) % 3, j)
        R[IDX[A][B]] += 2; R[IDX[A][Z[A, B]]] -= 1; R[IDX[A][Z[D, B]]] -= 1; R[IDX[B][Z[D, A]]] -= 1
    return R
RELQ = [relacion(i) for i in range(20)]; STAR = q200_star(); CACHE = {}
def ent(x): return type(x) is int
def forma(f): exige(type(f) is list and len(f) == NV and all(map(ent, f)), "forma mal hecha"); return f
def prueba(l, pr, G):
    exige(type(pr) is list and pr and ent(pr[0]) and pr[0] > 0, "denominador"); v = [pr[0]*c for c in l]
    for t in pr[1:]:
        exige(type(t) is list and len(t) == 2 and ent(t[0]) and ent(t[1]) and 0 <= t[0] < len(G) and t[1] >= 0, "multiplicador")
        g = G[t[0]]
        for i in range(NV): v[i] -= t[1]*g[i]
    exige(min(v) >= 0, "la prueba lineal no cierra")
def hoja(r, G):
    exige(set(r) <= {"p", "D", "s", "o", "h", "c", "d", "q"}, "campos"); D = r["D"]; exige(ent(D) and D > 0, "D")
    for c in "sohcdq": exige(type(r.get(c, [])) is list, "campo "+c)
    R = [0]*NQ; addprod(R, D, S, S); N = 0
    def resta(n, q):
        for i, c in enumerate(q):
            if c: R[i] -= n*c
    for t in r.get("s", []):
        exige(type(t) is list and len(t) >= 3 and all(map(ent, t[:3])) and t[2] >= 0, "s"); T, P, n = t[:3]; N += n
        if T == -1: exige(P == -1 and len(t) == 3, "s*"); resta(n, STAR); continue
        exige(len(t) == 5 and 0 <= T < 1 << 14 and 0 <= P < 14 and not T >> P & 1, "T,P"); bl = [b for b in range(14) if T >> b & 1]
        wT = lin([(b, 1) for b in bl]); prueba(comb((1, S), (-2, wT)), t[3], G); prueba(comb((2, wT), (2, e(P)), (-1, S)), t[4], G)
        key = (T, P)
        if key not in CACHE: CACHE[key] = q200_TP(bl, P)
        resta(n, CACHE[key])
    for t in r.get("o", []):
        exige(type(t) is list and len(t) == 4 and ent(t[0]) and 0 <= t[0] < 1 << 14 and type(t[1]) is list and t[1] and all(map(ent, t[1])) and ent(t[2]) and t[2] >= 0, "o")
        O = [b for b in range(14) if t[0] >> b & 1]; B = t[1]; n = t[2]; N += n
        exige(all(0 <= b < 14 for b in B) and len(set(B)) == len(B) and not set(B) & set(O), "bloques del arco")
        exige(all(not touch(a, b) for a in O for b in O+B), "O toca"); prueba(comb((2, lin([(b, 1) for b in O+B])), (-1, S)), t[3], G)
        key = (t[0], tuple(B))
        if key not in CACHE: CACHE[key] = q200_arco(O, B)
        resta(n, CACHE[key])
    exige(4*N == D, "los pesos no suman 1")
    for t in r.get("h", []):
        exige(type(t) is list and len(t) == 2 and ent(t[0]) and 0 <= t[0] < 20 and ent(t[1]) and t[1] >= 0, "h"); resta(50*t[1], RELQ[t[0]])
    porA = {}
    def acum(a, n, f):
        v = porA.setdefault(a, [0]*NV)
        for i, c in enumerate(f):
            if c: v[i] += n*c
    for t in r.get("c", []):
        exige(type(t) is list and len(t) == 3 and all(map(ent, t)) and 0 <= t[0] < len(G) and 0 <= t[1] < len(G) and t[2] >= 0, "c"); acum(t[0], t[2], G[t[1]])
    for t in r.get("d", []):
        exige(type(t) is list and len(t) == 4 and ent(t[2]) and 0 <= t[2] < len(G) and ent(t[3]) and t[3] >= 0, "d"); prueba(forma(t[0]), t[1], G); acum(t[2], t[3], t[0])
    for a, v in porA.items(): addprod(R, -50, G[a], v)
    for t in r.get("q", []):
        exige(type(t) is list and len(t) == 1+NV and all(map(ent, t)) and t[0] >= 0, "q"); addprod(R, -50*t[0], t[1:], t[1:])
    exige(min(R) >= 0, "R tiene un coeficiente negativo")
def nada(x): raise Mal("numero no entero")
def unico(ps):
    d = dict(ps); exige(len(d) == len(ps), "clave repetida"); return d
def leer(fn):
    with lzma.open(fn, "rt", encoding="ascii") as fh: return [json.loads(l, parse_float=nada, parse_constant=nada, object_pairs_hook=unico) for l in fh]
def camino(p): exige(type(p) is str and set(p) <= {"0", "1"}, "camino"); return p
def cabeza(folder):
    L = leer(os.path.join(folder, "top.jsonl.xz")); exige(set(L[0]) == {"root"}, "raiz"); root = [forma(f) for f in L[0]["root"]]; cortes = {}
    for r in L[1:]: exige(set(r) == {"p", "h"} and camino(r["p"]) not in cortes, "tope"); cortes[r["p"]] = forma(r["h"])
    return root, cortes
def parte(arg):
    folder, fn = arg
    try:
        root, top = cabeza(folder); L = leer(fn); cortes, hojas = {}, []
        for r in L:
            exige(type(r) is dict and "p" in r and ("h" in r) , "registro") if "D" not in r else exige("p" in r, "registro"); p = camino(r["p"])
            exige(p not in cortes and p not in top, "nodo repetido")
            if "D" in r: hojas.append(p)
            else: exige(set(r) == {"p", "h"}, "corte"); cortes[p] = forma(r["h"])
        exige(len(set(hojas)) == len(hojas) and not set(hojas) & set(cortes), "hoja repetida")
        for r in L:
            if "D" not in r: continue
            G = list(root); p = r["p"]
            for i in range(len(p)):
                h = cortes.get(p[:i], top.get(p[:i])); exige(h is not None, "falta un antepasado"); G.append(h if p[i] == "0" else [-c for c in h])
            hoja(r, G)
        return fn, None, sorted(cortes), sorted(hojas)
    except (Mal, KeyError, TypeError, ValueError, IndexError) as ex: return fn, "%s: %s" % (type(ex).__name__, ex), [], []
def main(folder, procs):
    root, top = cabeza(folder); print("formas raiz:", len(root), clase_raiz(root)); files = sorted(glob.glob(os.path.join(folder, "part-*.jsonl.xz")), key=lambda f: -os.path.getsize(f))
    cortes, hojas, mal = set(top), set(), 0
    with Pool(procs) as pool:
        for fn, err, c, h in pool.imap_unordered(parte, [(folder, f) for f in files]):
            if err: print("RECHAZA", os.path.basename(fn), err); mal += 1
            if (cortes | hojas) & (set(c) | set(h)): print("NODO REPETIDO ENTRE ARCHIVOS", fn); mal += 1
            cortes |= set(c); hojas |= set(h)
    todos = cortes | hojas
    if cortes & hojas or "" not in todos: mal += 1; print("arbol mal formado")
    falta = [p for p in cortes for b in "01" if p+b not in todos]; huerf = [p for p in todos if p and p[:-1] not in cortes]
    if falta or huerf: mal += 1; print("faltan", falta[:3], "sobran", huerf[:3])
    print("archivos:", len(files), "cortes:", len(cortes), "hojas:", len(hojas), "->", "VALIDO" if not mal else "NO VALIDO"); return mal
if __name__ == "__main__": sys.exit(1 if main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else os.cpu_count()) else 0)
