#!/usr/bin/env python3
"""Verificador del auditor (ronda 1) para los certificados de celdas del borrador sobre Erdos #128.

Escrito desde el enunciado y desde CERTIFICATE_FORMAT.md, ANTES de leer cualquier codigo del autor.
Solo biblioteca estandar y enteros de Python. Uso:
    python3 -I auditor_verifier.py archivo.jsonl.xz [...]      # verifica
Que prueba si acepta: para todo w >= 0 en R^k, con s = suma, existe f con 0<=f<=w, suma f = s/2 y
sum_{uv in E} f_u f_v <= s^2/50 (usando el Lema 4 para los w con un independiente de peso >= 2s/5).
"""
import json, lzma, sys
from itertools import combinations


class Bad(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Bad(msg)


def _nofloat(x):
    raise Bad("numero no entero: %s" % x)


def _pairs(ps):
    d = {}
    for k, v in ps:
        need(k not in d, "clave repetida %r" % k)
        d[k] = v
    return d


DEC = json.JSONDecoder(parse_float=_nofloat, parse_constant=_nofloat, object_pairs_hook=_pairs)


def is_int(x):
    return type(x) is int


def int_vec(v, k):
    return type(v) is list and len(v) == k and all(type(x) is int for x in v)


def graph6(s):
    need(type(s) is str and len(s) >= 1, "graph6 vacio")
    b = [ord(c) - 63 for c in s]
    need(all(0 <= x < 64 for x in b), "graph6: caracter invalido")
    n = b[0]
    need(1 <= n <= 62, "graph6: tamano")
    nb = n * (n - 1) // 2
    need(len(b) == 1 + (nb + 5) // 6, "graph6: longitud")
    bits = [(x >> (5 - i)) & 1 for x in b[1:] for i in range(6)]
    need(not any(bits[nb:]), "graph6: relleno")
    adj = [0] * n
    it = 0
    for j in range(1, n):
        for i in range(j):
            if bits[it]:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
            it += 1
    return n, adj


def automorphisms(n, adj):
    """todos los automorfismos, por extension vertice a vertice (sin refinamientos)"""
    out = []
    deg = [bin(a).count("1") for a in adj]
    img = [0] * n

    def go(i, used):
        if i == n:
            out.append(tuple(img))
            return
        for c in range(n):
            if used >> c & 1 or deg[c] != deg[i]:
                continue
            if all((adj[i] >> j & 1) == (adj[c] >> img[j] & 1) for j in range(i)):
                img[i] = c
                go(i + 1, used | 1 << c)
    go(0, 0)
    return out


def check_root(root, n, adj):
    need(type(root) is list and len(root) >= n, "raiz corta")
    for g in root:
        need(int_vec(g, n), "forma raiz mal formada")
    for i in range(n):
        need(root[i] == [1 if j == i else 0 for j in range(n)], "la forma %d no es e_%d" % (i, i))
    auts = None
    reps = []          # representantes en orden de aparicion
    stab = {}          # rep -> automorfismos que fijan los anteriores
    cur = None
    for g in root[n:]:
        st = set(g)
        if st <= {2, -3}:
            I = [i for i in range(n) if g[i] == -3]
            need(all(not (adj[u] >> v & 1) for u, v in combinations(I, 2)), "conjunto no independiente")
        elif sorted(g) == [-1] + [0] * (n - 2) + [1]:
            a, b = g.index(1), g.index(-1)
            if auts is None:
                auts = automorphisms(n, adj)
                cur = auts
            if a not in stab:
                stab[a] = cur
                reps.append(a)
                cur = [p for p in cur if p[a] == a]
            need(any(p[a] == b for p in stab[a]), "simetria no justificada %d,%d" % (a, b))
        else:
            raise Bad("forma raiz desconocida")


def nonneg_after(base, d, pairs, forms, k):
    """d*base - sum m*forms[a] tiene coeficientes >= 0"""
    v = [d * x for x in base]
    for a, m in pairs:
        ga = forms[a]
        for i in range(k):
            if ga[i]:
                v[i] -= m * ga[i]
    return all(x >= 0 for x in v)


def parse_mult(A, m):
    need(type(A) is list and len(A) >= 1 and is_int(A[0]) and A[0] > 0, "multiplicadores mal formados")
    for q in A[1:]:
        need(type(q) is list and len(q) == 2 and is_int(q[0]) and is_int(q[1]), "multiplicador mal formado")
        need(0 <= q[0] < m and q[1] >= 0, "multiplicador fuera de rango o negativo")
    return A[0], A[1:]


def check_leaf(L, forms, k, adj, K=50):
    m = len(forms)
    D = L["D"]
    need(is_int(D) and D > 0, "D")
    for key in "scq":
        need(type(L[key]) is list, "lista " + key)
    need(len(L["s"]) > 0, "sin estrategias")
    # P[i][j]: matriz cualquiera cuya simetrizacion da la forma cuadratica (escala D)
    P = [[0] * k for _ in range(k)]
    tot = 0
    for S in L["s"]:
        need(type(S) is list, "estrategia")
        if len(S) >= 1 and S[0] == -1:
            need(len(S) in (3, 5) and all(is_int(x) for x in S[:3]), "estrategia w/2")
            c = S[2]
            need(c >= 0, "peso negativo")
            tot += 4 * c
            for i in range(k):           # 4*Q(w/2) = sum_{ij in E} w_i w_j
                for j in range(i + 1, k):
                    if adj[i] >> j & 1:
                        P[i][j] += c
            continue
        need(len(S) == 5 and all(is_int(x) for x in S[:3]), "estrategia mal formada")
        T, p, c, A, B = S
        need(0 <= T < 1 << k and 0 <= p < k and not T >> p & 1, "T,p")
        need(c >= 0, "peso negativo")
        tot += 4 * c
        eps = [-1 if T >> i & 1 else 1 for i in range(k)]        # s - 2w(T)
        d, prs = parse_mult(A, m)
        need(nonneg_after(eps, d, prs, forms, k), "A no prueba s-2w(T)>=0")
        Tp = T | 1 << p
        eps2 = [1 if Tp >> i & 1 else -1 for i in range(k)]      # 2w(T+p) - s
        d, prs = parse_mult(B, m)
        need(nonneg_after(eps2, d, prs, forms, k), "B no prueba 2w(Tp)-s>=0")
        # 4Q = 4*sum_{uv in E(T)} w_u w_v + 2*(s-2w(T))*w(N(p) cap T)
        NT = adj[p] & T
        for i in range(k):
            if T >> i & 1:
                for j in range(i + 1, k):
                    if T >> j & 1 and adj[i] >> j & 1:
                        P[i][j] += 4 * c
            if NT >> i & 1:
                for j in range(k):
                    P[i][j] += 2 * c * eps[j]
    need(tot == D, "los pesos no suman 1")
    acc = {}
    for t in L["c"]:
        need(type(t) is list and len(t) == 3 and all(is_int(x) for x in t), "producto mal formado")
        a, b, c = t
        need(0 <= a < m and 0 <= b < m and c >= 0, "producto fuera de rango o negativo")
        v = acc.setdefault(a, [0] * k)
        gb = forms[b]
        for i in range(k):
            if gb[i]:
                v[i] += c * gb[i]
    for a, v in acc.items():
        ga = forms[a]
        for i in range(k):
            if ga[i]:
                x = ga[i]
                Pi = P[i]
                for j in range(k):
                    Pi[j] += x * v[j]
    for t in L["q"]:
        need(int_vec(t, k + 1) and t[0] >= 0, "cuadrado mal formado")
        c, l = t[0], t[1:]
        for i in range(k):
            if l[i]:
                x = c * l[i]
                Pi = P[i]
                for j in range(k):
                    Pi[j] += x * l[j]
    # s^2/K - ... : coef(w_i^2)=1/K, coef(w_i w_j)=2/K ; multiplicamos por K*D
    for i in range(k):
        need(D - K * P[i][i] >= 0, "coef w_%d^2 negativo" % i)
        for j in range(i + 1, k):
            need(2 * D - K * (P[i][j] + P[j][i]) >= 0, "coef w_%d w_%d negativo" % (i, j))


def load(path):
    with lzma.open(path, "rt", encoding="ascii", newline="\n") as fh:
        for line in fh:
            if line.strip() == "":
                raise Bad("linea vacia")
            obj = DEC.decode(line)
            need(type(obj) is dict, "linea no es objeto")
            yield obj


def verify_objects(objs, K=50):
    it = iter(objs)
    H = next(it)
    need(set(H) == {"core", "root"}, "encabezado")
    k, adj = graph6(H["core"])
    for i in range(k):
        for j in range(i + 1, k):
            need(not (adj[i] >> j & 1 and adj[i] & adj[j]), "hay un triangulo")
    root = H["root"]
    check_root(root, k, adj)
    split, leaves = {}, {}
    for o in it:
        need("p" in o and type(o["p"]) is str and set(o["p"]) <= {"0", "1"}, "camino")
        p = o["p"]
        need(p not in split and p not in leaves, "camino repetido")
        if set(o) == {"p", "h"}:
            need(int_vec(o["h"], k), "corte")
            split[p] = o["h"]
        elif set(o) == {"p", "D", "s", "c", "q"}:
            leaves[p] = o
        else:
            raise Bad("registro desconocido")
    # arbol: recorrido desde la raiz; todo nodo existe exactamente una vez y no sobra ninguno
    stack = [("", list(root))]
    nl = ns = 0
    while stack:
        p, forms = stack.pop()
        if p in split:
            ns += 1
            h = split[p]
            stack.append((p + "0", forms + [h]))
            stack.append((p + "1", forms + [[-x for x in h]]))
        elif p in leaves:
            nl += 1
            try:
                check_leaf(leaves[p], forms, k, adj, K)
            except Bad as e:
                raise Bad("hoja %r: %s" % (p, e))
        else:
            raise Bad("falta el nodo %r" % p)
    need(nl == len(leaves) and ns == len(split), "nodos colgados")
    return H["core"], k, nl


def verify(path, K=50):
    return verify_objects(load(path), K)


if __name__ == "__main__":
    ok = True
    for f in sys.argv[1:]:
        try:
            core, k, nl = verify(f)
            print("OK    %s k=%d hojas=%d %s" % (core, k, nl, f.rsplit("/", 1)[-1]), flush=True)
        except Exception as e:
            ok = False
            print("MAL   %s: %s: %s" % (f, type(e).__name__, e), flush=True)
    sys.exit(0 if ok else 1)
