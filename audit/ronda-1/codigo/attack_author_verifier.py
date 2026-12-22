#!/usr/bin/env python3
"""Auditor: ataque diferencial a stageB/verify_cells.py. Muta certificados chicos y compara el veredicto del autor con
el de auditor_verifier.py; despues prueba falsificaciones dirigidas (como texto, pasando por el lector del autor).
Uso: attack_author_verifier.py carpeta_stageB semilla mutaciones"""
import copy, glob, json, lzma, os, random, sys, tempfile
sys.path.insert(0, sys.argv[1]); sys.path.insert(1, os.path.dirname(os.path.abspath(__file__)))
import verify_cells as A, auditor_verifier as M
rnd = random.Random(int(sys.argv[2])); N = int(sys.argv[3]); C = sys.argv[1] + "/certificates/"
base = [A.load(f) for p in ("k5_", "k8_", "k9_", "k10_e0") for f in glob.glob(C + p + "*")]
def va(L):
    try: A.verify(L); return True
    except Exception: return False
def vm(L):
    try: M.verify_objects(L); return True
    except Exception: return False
junk = lambda: rnd.choice([-1, 0, 1, 2, -3, 7, 10**30, -10**30, True, None, "1", 1.0, [], [1], {}])
def mutate(L):
    r = rnd.choice(L); path = []; x = r
    while True:
        ks = list(x) if type(x) is dict else list(range(len(x)))
        if not ks: return
        k = rnd.choice(ks)
        if type(x[k]) in (dict, list) and x[k] and rnd.random() < .85: x = x[k]; continue
        op = rnd.random()
        if type(x[k]) is int and op < .6: x[k] += rnd.choice([-1, 1, 2, -2, 5, -50, 50, x[k], -x[k], -2*x[k]])
        elif op < .7: x[k] = junk()
        elif op < .85 and type(x) is list: x.append(copy.deepcopy(rnd.choice(x)))
        elif type(x) is list: del x[k]
        else: x[k] = junk()
        return
acc = rej = 0; dif = []
for t in range(N):
    L = copy.deepcopy(rnd.choice(base[:3] if rnd.random() < .7 else base))
    for _ in range(rnd.choice([1, 1, 1, 2, 3])): mutate(L)
    if rnd.random() < .1 and len(L) > 2: rnd.shuffle(L[1:])
    x, y = va(copy.deepcopy(L)), vm(copy.deepcopy(L))
    if x != y: dif.append((x, y, L))
    acc += x; rej += not x
print("mutaciones: autor acepta %d, rechaza %d, diferencias con el auditor %d" % (acc, rej, len(dif)))
for x, y, L in dif[:4]: print("  autor", x, "auditor", y, json.dumps(L)[:300])
print("autor acepta lo que el auditor rechaza:", sum(1 for x, y, _ in dif if x))
# --- falsificaciones dirigidas, en texto
c5 = [json.dumps(r) for r in A.load(glob.glob(C + "k5_*")[0])]; k8 = A.load(glob.glob(C + "k8_*")[0])
H, Lf = json.loads(c5[0]), json.loads(c5[1])
half = lambda D: {"D": D, "s": [[-1, 0, D//4]], "c": [], "q": [], "p": ""}
def case(name, lines):
    fd, fn = tempfile.mkstemp(suffix=".jsonl.xz"); os.close(fd)
    with lzma.open(fn, "wt") as f: f.write("\n".join(lines) + "\n")
    ok, msg = A.job(fn); os.unlink(fn); print("  %-46s %s" % (name, "ACEPTADO !!!" if ok else "rechazado: " + msg.split(":", 1)[1].strip()[:80])); return ok
S = json.dumps; bad = 0
h = lambda **k: S(dict(H, **k))
bad += case("solo f=w/2 (falso en C5)", [c5[0], S(half(4))])
bad += case("clave D repetida", [c5[0], c5[1][:-1] + ', "D": 1}'])
bad += case("D en notacion exponencial", [c5[0], c5[1].replace('"D": 17400', '"D": 174e2')])
bad += case("NaN en D", [c5[0], c5[1].replace('"D": 17400', '"D": NaN')])
bad += case("Infinity en c", [c5[0], S(dict(half(4), c=[[0, 0, 1]])).replace("[0, 0, 1]", "[0, 0, -Infinity]")])
bad += case("raiz con forma negativa -s (cono vacio)", [h(root=H["root"] + [[-1]*5]), S(half(4))])
bad += case("raiz con {2,-3} todo -3", [h(root=H["root"] + [[-3]*5]), S(half(4))])
bad += case("forma raiz larga (6 entradas)", [h(root=H["root"] + [[2, 2, 2, 2, 2, -3]]), S(half(4))])
bad += case("sin formas de coordenadas", [h(root=H["root"][5:]), c5[1]])
bad += case("K5 en la cabecera", [h(core="D~{"), S(half(4))])
assert case("control: K1 con f=w/2 es VERDADERO, debe aceptar", [S({"core": "@", "root": [[1]]}), S(half(4))])
bad += case("corte con h=0 y una sola hoja", [c5[0], S({"p": "", "h": [0]*5}), S(dict(Lf, p="0"))])
bad += case("ciclo/hijo con camino unicode", [c5[0], S({"p": "", "h": [0]*5}), S(dict(Lf, p="0")), S(dict(Lf, p="\uff11"))])
bad += case("hoja y corte en el mismo nodo", [c5[0], c5[1], S({"p": "", "h": [1, 0, 0, 0, 0]})])
bad += case("indice negativo de forma en c", [c5[0], S(dict(Lf, c=Lf["c"] + [[-1, 0, 5]]))])
bad += case("peso de estrategia negativo", [c5[0], S(dict(Lf, s=Lf["s"] + [[-1, 0, -100]]))])
bad += case("T con p adentro", [c5[0], S(dict(Lf, s=[[3, 1, Lf["D"]//4, [1], [1]]]))])
bad += case("T fuera de rango", [c5[0], S(dict(Lf, s=[[32+3, 4, Lf["D"]//4, [1], [1]]]))])
bad += case("denominador negativo en multiplicadores", [c5[0], S(dict(Lf, s=[[1, 2, Lf["D"]//4, [-1], [-1]]]))])
bad += case("D negativo", [c5[0], S(dict(Lf, D=-4, s=[[-1, 0, -1]], c=[]))])
bad += case("constante como campo de la cabecera", [h(K=1), c5[1]])
# cadena de estabilizadores: el 2o representante usa la orbita del grupo entero, no la del estabilizador
bad += case("simetria: orbita del grupo entero", [h(root=H["root"][:10] + [[1, -1, 0, 0, 0], [0, 1, -1, 0, 0]]), c5[1]])
bad += case("simetria: orden circular a>b, b>a", [h(root=H["root"][:10] + [[1, -1, 0, 0, 0], [-1, 1, 0, 0, 0]]), c5[1]])
bad += case("basura despues del JSON", [c5[0], c5[1] + " 1"])
print("falsificaciones aceptadas:", bad)
