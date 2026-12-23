#!/usr/bin/env python3
"""Auditor: intenta enganar a stageB/vega/verify_vega.py. (1) mutaciones al azar de partes y raiz, comparando con auditor_vega.py; (2) falsificaciones dirigidas.
Uso: python3 ataque_vega.py carpeta_stageB_vega semilla mutaciones"""
import copy, glob, json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import auditor_vega as M
base, seed, NM = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); sys.path.insert(0, base); import verify_vega as A
rnd = random.Random(seed); C = os.path.join(base, "certificate"); root, top = A.read_top(C)
files = sorted(glob.glob(C+"/part-*.jsonl.xz"), key=os.path.getsize)[:60]; PART = {f: A.load(f) for f in files}
def autor(L, R=root, T=top):
    try: A.check_root(R); A.check_part(L, R, T); return True, ""
    except A.Reject as e: return False, str(e)
    except Exception as e: return False, "%s: %s" % (type(e).__name__, e)
def mio(L, R=root, T=top):
    try:
        M.clase_raiz([M.forma(f) for f in R]); nod = {}
        for r in L: M.exige(M.camino(r["p"]) not in nod, "repetido"); nod[r["p"]] = r
        ini = min(nod, key=len); vis = 0; pila = [ini]
        while pila:
            p = pila.pop(); M.exige(p in nod, "falta"); r = nod[p]; vis += 1
            if "D" not in r: M.exige(set(r) == {"p", "h"}, "corte"); M.forma(r["h"]); pila += [p+"0", p+"1"]; continue
            G = [list(f) for f in R]
            for i in range(len(p)):
                h = T.get(p[:i]) or (nod[p[:i]]["h"]); G.append(h if p[i] == "0" else [-c for c in h])
            M.hoja(r, G)
        M.exige(vis == len(nod), "sobran"); return True, ""
    except Exception as e: return False, "%s: %s" % (type(e).__name__, e)
def hojas(L): return [r for r in L if "D" in r]
def enteros(x, ruta=()):
    if type(x) is int: yield ruta
    elif type(x) is list:
        for i, y in enumerate(x): yield from enteros(y, ruta+(i,))
def pon(x, ruta, f):
    for i in ruta[:-1]: x = x[i]
    x[ruta[-1]] = f(x[ruta[-1]])
OPS = [lambda v: v+1, lambda v: v-1, lambda v: -v, lambda v: 0, lambda v: 2*v, lambda v: v+rnd.randrange(1, 140), lambda v: v^(1 << rnd.randrange(14)), lambda v: v*51//50, lambda v: v*999//1000]
st = dict(ambos_aceptan=0, ambos_rechazan=0); dif = []; malo = 0
for _ in range(NM):
    f = rnd.choice(files); L = copy.deepcopy(PART[f]); R = root; q = rnd.random()
    if q < .1: R = copy.deepcopy(root); g = rnd.choice(R[rnd.choice((0, 26)):]); i = rnd.randrange(26); g[i] = rnd.choice(OPS)(g[i])
    elif q < .2 and len(L) > 1: r = rnd.choice(L); (L.remove(r) if rnd.random() < .5 else L.append(copy.deepcopy(r)))
    else:
        r = rnd.choice(hojas(L)); k = rnd.choice([k for k in r if k not in "p"])
        if k == "D": r["D"] = rnd.choice(OPS)(r["D"])
        elif r[k]:
            t = rnd.randrange(len(r[k]))
            if rnd.random() < .15: del r[k][t]
            else: rutas = list(enteros(r[k][t])); pon(r[k][t], rnd.choice(rutas), rnd.choice(OPS))
    a, m = autor(L, R), mio(L, R)
    if a[0] == m[0]: st["ambos_aceptan" if a[0] else "ambos_rechazan"] += 1
    else: dif.append((a, m)); malo += a[0]
print("mutaciones:", st, "diferencias:", len(dif), "| autor acepta y auditor rechaza:", malo)
for d in dif[:5]: print("   ", d)
# ---- dirigidas
def con(*ks): return next(copy.deepcopy(L) for L in PART.values() if any(all(k in r and r[k] for k in ks) for r in hojas(L)))
def h1(L, *ks): return next(r for r in hojas(L) if all(k in r and r[k] for k in ks))
F = []; Rr = lambda: copy.deepcopy(root)
def caso(n, L, R=root, T=top): F.append((n, L, R, T))
L = con("s"); r = h1(L, "s"); r["s"].append([-1, -1, 0]); caso("control: candidato * con peso 0 (valido)", L)
L = con("s"); r = h1(L, "s"); r["s"][0][2] += 1; caso("suma de pesos distinta de 1", L)
L = con("s"); r = h1(L, "s"); r["s"] += [[-1, -1, -r["D"]], [-1, -1, r["D"]]]; caso("peso negativo compensado", L)
L = con("s"); r = h1(L, "s"); [r.pop(k, 0) for k in "ohcdq"]; caso("hoja sin multiplicadores", L)
L = con("s"); r = h1(L, "s"); r["D"] = 4; r["s"] = [[-1, -1, 1]]; [r.pop(k, 0) for k in "ohcdq"]; caso("solo f = mu/2", L)
L = con("s"); r = h1(L, "s"); r["D"] = 0; r["s"] = []; [r.pop(k, 0) for k in "ohcdq"]; caso("hoja vacia con D = 0", L)
L = con("s"); r = h1(L, "s"); r["D"] = True; caso("D booleano", L)
L = con("c"); r = h1(L, "c"); r["c"].append([-1, 0, 5]); caso("indice negativo en c", L)
L = con("c"); r = h1(L, "c"); r["c"].append([10**6, 0, 5]); caso("indice fuera de rango en c", L)
L = con("h"); r = h1(L, "h"); r["h"].append([-1, 5]); caso("relacion con indice -1", L)
L = con("d"); r = h1(L, "d"); r["d"].append([[-1]*26, [1], 0, 1]); caso("forma derivada negativa sin prueba", L)
L = con("d"); r = h1(L, "d"); r["d"].append([[-1]*14+[0]*12, [0], 0, 1]); caso("prueba con denominador 0", L)
L = con("d"); r = h1(L, "d"); r["d"].append([[-1]*14+[0]*12, [-1], 0, 1]); caso("prueba con denominador negativo", L)
L = con("d"); r = h1(L, "d"); r["d"].append([[-1]*14+[0]*12, [1, [0, -1]], 0, 1]); caso("prueba con multiplicador negativo", L)
L = con("o"); r = h1(L, "o"); r["o"][0][1] = []; caso("arco sin bloques", L)
L = con("o"); r = h1(L, "o"); r["o"][0][1] = r["o"][0][1]*2; caso("arco con bloques repetidos", L)
L = con("o"); r = h1(L, "o"); r["o"][0][0] = -1; caso("conjunto libre -1", L)
L = con("o"); r = h1(L, "o"); r["o"][0][3] = [1]; caso("arco sin prueba de masa", L)
L = con("q"); r = h1(L, "q"); r["q"][0][0] = -r["q"][0][0]; caso("cuadrado con signo negativo", L)
L = con("s"); r = h1(L, "s"); r["x"] = 1; caso("campo desconocido", L)
L = con("s"); r = h1(L, "s"); r["h"] = [0]*26; r.pop("D"); caso("hoja disfrazada de corte", L)
L = con("s"); L.append({"p": L[0]["p"]+"01010101", "h": [0]*26}); caso("nodo inalcanzable", L)
L = [{"p": files[0].split("part-")[1].split(".")[0], "h": [0]*26}]; caso("corte sin hijos", L)
for n, g in (("raiz: L2 con bloques que se tocan", [-3, 2, 2, 2, -3, 2, 2]+[2]*7+[0]*12), ("raiz: simetria fuera de la orbita", [0]*6+[1]+[0]*2+[-1]+[0]*16), ("raiz: corte invertido parcial", [0]*8+[-1, 1, 1, -1, -1, 1]+[0]*12),
             ("raiz: simetria con un grado medio", [1]+[0]*13+[-1]+[0]*11), ("raiz: forma nula", [0]*26), ("raiz: forma -s", [-1]*14+[0]*12)): R = Rr(); R.append(g); caso(n, con("s"), R)
sims = [g for g in root[26:] if not any(g[14:]) and sorted(g[:14]) == [-1]+[0]*12+[1]]; a = sims[-1].index(1); R = Rr(); g = [0]*26; g[sims[-1].index(-1)] = 1; g[a] = -1; R.append(g); caso("raiz: a>=b y despues b>=a", con("s"), R)
R = Rr(); R[3] = [2*x for x in R[3]]; caso("raiz: unidad por 2", con("s"), R)
print("dirigidas:")
for n, L, R, T in F: a, m = autor(L, R, T), mio(L, R, T); print("  %-42s autor: %-9s auditor: %-9s %s" % (n, "ACEPTA" if a[0] else "rechaza", "ACEPTA" if m[0] else "rechaza", a[1][:60]))
def crudo(txt):
    import lzma, tempfile
    with tempfile.NamedTemporaryFile(suffix=".xz") as t:
        t.write(lzma.compress(txt.encode())); t.flush(); res = []
        for ld in (A.load, M.leer):
            try: ld(t.name); res.append("ACEPTA")
            except Exception as e: res.append("rechaza (%s)" % type(e).__name__)
    return res
for n, t in (("clave repetida", '{"p":"0","D":4,"D":8}'), ("NaN", '{"p":"0","D":NaN}'), ("Infinity", '{"p":"0","D":Infinity}'), ("4e2", '{"p":"0","D":4e2}'), ("4.0", '{"p":"0","D":4.0}'), ("basura al final", '{"p":"0","D":4} x')): print("  lectura: %-18s autor/auditor:" % n, crudo(t))
