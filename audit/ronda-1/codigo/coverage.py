#!/usr/bin/env python3
"""Auditor: que nucleos del borrador estan ya cubiertos por resultados previos. Para cada nucleo busca (y verifica) un homomorfismo
explicito al grafo de Clebsch (Reznikov, 17-dic-2026) y marca los de <= 11 vertices y el de 12 de Nunez Gallego-Albertos (4-dic-2026).
Uso: coverage.py carpeta_de_certificados"""
import glob, json, lzma, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import auditor_verifier as V
CL = [sum(1 << (x ^ d) for d in (1, 2, 4, 8, 15)) for x in range(16)]
NUNEZ12 = [2224, 2752, 960, 3584, 1793, 833, 1062, 1031, 2100, 62, 216, 267]
def hom(n, A, m, B, inj=False, transitivo=False):
    dom0 = [(1 << m)-1]*n
    def go(dom, done, f):
        left = [v for v in range(n) if v not in f]
        if not left: return dict(f)
        v = min(left, key=lambda v: bin(dom[v]).count("1")); d = dom[v]
        while d:
            h = (d & -d).bit_length()-1; d &= d-1; e = dom[:]; ok = True
            for u in left:
                if u == v: continue
                if A[v] >> u & 1: e[u] &= B[h]
                elif inj: e[u] &= ~B[h]
                if inj: e[u] &= ~(1 << h)
                if not e[u]: ok = False; break
            if ok:
                r = go(e, None, {**f, v: h})
                if r: return r
            if not f and transitivo: break   # objetivo vertice-transitivo: basta una imagen para el primer vertice
        return None
    return go(dom0, None, {})
KNOWN = {"DUW": "Andrasfai G2", "GCrb`o": "Andrasfai G3", "J?bFF`wN?{?": "Andrasfai G4", "ICOf@pSb?": "Petersen, Razborov 3.7"}
rows = []
for fn in glob.glob(sys.argv[1] + "/*.xz"):
    g = json.loads(lzma.open(fn, "rt").readline())["core"]; k, A = V.graph6(g)
    f = hom(k, A, 16, CL, transitivo=True)
    if f: assert all(CL[f[u]] >> f[v] & 1 for u in range(k) for v in range(k) if A[u] >> v & 1)
    why = []
    if g in KNOWN: why.append(KNOWN[g])
    if f: why.append("hom a Clebsch " + "".join("%x" % f[v] for v in range(k)))
    if k <= 11: why.append("<=11 vertices (Nunez)")
    if k == 12 and hom(12, A, 12, NUNEZ12, True): why.append("el de 12 vertices de Nunez")
    rows.append((k, g, g in KNOWN, bool(f), k <= 11 or any("12 vert" in x for x in why), "; ".join(why), os.path.basename(fn)))
rows.sort()
for r in rows: print("%2d %-22s %-26s %s" % (r[0], r[1], r[6], r[5] or "-- sin antecedente encontrado"))
c = [r for r in rows if r[0] < 16]; d = [r for r in c if not r[2]]
print("nucleos 5..13: %d; declarados nuevos: %d; de esos -> Clebsch: %d; Nunez: %d; alguno de los dos: %d; quedan: %d" % (
    len(c), len(d), sum(r[3] for r in d), sum(r[4] for r in d), sum(r[3] or r[4] for r in d), sum(not (r[3] or r[4]) for r in d)))
