#!/usr/bin/env python3
"""Pruebas del verificador del auditor: acepta genuinos, rechaza certificados adulterados."""
import copy, random, sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import auditor_verifier as V
CERT = sys.argv[1]
random.seed(1)


def rej(name, objs, K=50, must=True):
    try:
        V.verify_objects(copy.deepcopy(objs), K)
        r = False
    except Exception as e:
        r, why = True, "%s: %s" % (type(e).__name__, e)
    print(("rechaza " if r else "ACEPTA  ") + name + ((" -- " + why[:90]) if r else ""))
    if must and not r:
        sys.exit("FALLO DE LA PRUEBA: " + name)
    return r


import re, os
f5 = [f for f in os.listdir(CERT) if f.startswith("k5_")][0]
f9 = [f for f in os.listdir(CERT) if f.startswith("k9_")][0]
f12 = [f for f in os.listdir(CERT) if f.startswith("k12_a42")][0]
c5 = list(V.load(CERT + "/" + f5)); c9 = list(V.load(CERT + "/" + f9)); c12 = list(V.load(CERT + "/" + f12))
for c in (c5, c9, c12):
    print("acepta", V.verify_objects(copy.deepcopy(c)))
rej("C5 con constante 1/51", c5, 51)
def mut(base, name, fn, must=True):
    c = copy.deepcopy(base); fn(c); return rej(name, c, must=must)
mut(c9, "falta una hoja", lambda c: c.pop(next(i for i, o in enumerate(c) if "D" in o)))
mut(c9, "falta un corte", lambda c: c.pop(next(i for i, o in enumerate(c) if "h" in o)))
mut(c9, "hoja duplicada", lambda c: c.append(c[-1]))
mut(c9, "nodo colgado", lambda c: c.append(dict(c[-1], p="0" * 60)))
mut(c5, "producto negativo", lambda c: c[1]["c"].append([0, 1, -5]))
mut(c5, "cuadrado negativo", lambda c: c[1]["q"].append([-5, 1, 0, 0, 0, 0]))
mut(c5, "peso alterado", lambda c: c[1]["s"][0].__setitem__(2, c[1]["s"][0][2] + 1))
mut(c5, "peso negativo compensado", lambda c: (c[1]["s"].append([-1, 0, -10]), c[1]["s"][0].__setitem__(2, c[1]["s"][0][2] + 10)))
mut(c5, "flotante", lambda c: c[1].__setitem__("D", float(c[1]["D"])))
mut(c5, "booleano", lambda c: c[0]["root"][0].__setitem__(0, True))
mut(c5, "indice negativo", lambda c: c[1]["c"][0].__setitem__(0, -1))
mut(c5, "T con p adentro", lambda c: c[1]["s"][0].__setitem__(1, 1))
mut(c5, "sin multiplicadores", lambda c: c[1]["s"][0].__setitem__(3, [1]))
mut(c5, "multiplicador con denominador 0", lambda c: c[1]["s"][0].__setitem__(3, [0]))
mut(c5, "independiente falso", lambda c: c[0]["root"].append([-3, 2, -3, 2, 2]) or c[0]["root"].append([-3, -3, -3, 2, 2]))
mut(c5, "simetria no justificada", lambda c: c[0]["root"].append([0, 1, -1, 0, 0]))
mut(c5, "forma raiz inventada", lambda c: c[0]["root"].append([1, 1, -1, 0, 0]))
mut(c5, "campo extra", lambda c: c[1].__setitem__("x", 1))
mut(c5, "otro grafo (C4+K1)", lambda c: c[0].__setitem__("core", "Dl?"))
# grafo que NO es bueno: K3 y K5 en la cabecera deben caer por tener triangulos
mut(c5, "K5", lambda c: c[0].__setitem__("core", "D~{"))
print("TODO BIEN")
