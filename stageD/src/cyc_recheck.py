# Brute-force recheck of the record cyclotomic sets found by cyc2.c: symmetry, sum-freeness, exact min_a T, and S.
# D = union of the cosets g^c H (c in the bit mask, g the least primitive root), H the subgroup of index e in Z_p^*.
import math
c1 = 0.4392836029; c0 = 1 - c1
def gen(p):
    n = p - 1; f = [q for q in range(2, n + 1) if n % q == 0 and all(q % r for r in range(2, int(q ** .5) + 1))]
    return next(g for g in range(2, p) if all(pow(g, n // q, p) != 1 for q in f))
for p, e, mask in ((13, 3, 0x4), (29, 7, 0x50), (41, 4, 0x8), (71, 5, 0x10), (73, 18, 0x2a800), (97, 24, 0x980880),
                   (101, 5, 0x10), (113, 14, 0x2440), (211, 21, 0x120500), (277, 6, 0x1), (313, 12, 0x9)):
    g = gen(p); lg = {pow(g, i, p): i for i in range(p - 1)}
    D = sorted(x for x in range(1, p) if mask >> (lg[x] % e) & 1); S = set(D)
    sym = all((p - x) % p in S for x in D); sf = not any((x + y) % p in S for x in D for y in D)
    T = min(sum(p - 2 * min(a * s % p, p - a * s % p) for s in D) for a in range(1, p))
    lm = min(sum(math.cos(2 * math.pi * a * s / p) for s in D) for a in range(1, p))
    print(f'p={p} e={e} |H|={(p - 1) // e} |D|={len(D)} symmetric={sym} sum-free={sf} '
          f'minT={T}/{p * p}={T / p / p:.5f} S={c0 * len(D) / p + c1 * lm / p:.6f} '
          f'Lemma Y bound sqrt(p)(1-d)/d={math.sqrt(p) * (p - len(D)) / len(D):.1f}')
