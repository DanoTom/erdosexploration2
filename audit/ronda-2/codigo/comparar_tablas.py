#!/usr/bin/env python3
"""Auditor: compara los datos internos de verify_vega.py con los de auditor_vega.py (deducidos de la definicion). Uso: comparar_tablas.py stageB/vega"""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, sys.argv[1]); import auditor_vega as M, verify_vega as A
r14 = range(14); G = M.GAMMA
def dec(q): return [q[A.IDX[i, j]] for i in range(26) for j in range(i, 26)]          # al orden del auditor
print("bloques unidos:", all(A.FULL[i][j] == (M.REL[i][j] == "J") for i in r14 for j in r14), "| pares parciales y grados promedio:", A.DEG == M.Z and all(((i, j) in A.DEG) == (M.REL[i][j] == "P") for i in r14 for j in r14))
print("formas lineales L1, L4, L5, L6 (%d):" % len(A.MEAN), {tuple(f) for f in A.MEAN} == {f for f, c in M.FL.items() if c != "L3"}, "| corte L3: %d formas" % sum(c == "L3" for c in M.FL.values()))
print("relaciones cuadraticas (%d):" % len(A.INEQ), [dec(q) for q in A.INEQ] == M.RELQ if len(A.INEQ) == len(M.RELQ) else "distinta cantidad")
print("grupo de simetrias (%d):" % len(A.group()), {tuple(g) for g in A.group()} == set(G))
print("costo de w/2:", dec(A.half_cost(-1, -1)[0]) == M.STAR); n = mal = 0
for T in range(1 << 14):
    for P in r14:
        if T >> P & 1 or (T*14+P) % 7: continue
        bl = [b for b in r14 if T >> b & 1]; v, c = A.half_cost(T, P); wT = M.lin([(b, 1) for b in bl]); n += 1
        mal += dec(v) != M.q200_TP(bl, P) or c != [M.comb((1, M.S), (-2, wT)), M.comb((2, wT), (2, M.e(P)), (-1, M.S))]
print("mitades por bloques comparadas: %d, diferencias: %d" % (n, mal)); rnd = random.Random(5); n = mal = ra = rm = 0
while n < 25000:
    O = 0
    for b in rnd.sample(list(r14), rnd.randrange(0, 5)): O |= 1 << b
    B = rnd.sample(list(r14), rnd.randrange(1, 9)); OO = [b for b in r14 if O >> b & 1]; n += 1
    ok = not set(OO) & set(B) and all(not M.touch(a, b) for a in OO for b in OO+B)
    try: v, c = A.order_cost(O, B); acepta = True
    except A.Reject: acepta = False
    if acepta != ok: mal += 1; continue
    if ok: ra += 1; mal += dec(v) != M.q200_arco(OO, B) or c != [M.comb((2, M.lin([(b, 1) for b in OO+B])), (-1, M.S))]
print("arcos comparados: %d (%d validos), diferencias: %d" % (n, ra, mal))
