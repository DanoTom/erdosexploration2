#!/usr/bin/env python3
"""prior_coverage.py -- which of our certified graphs were already covered by earlier public work. Standard library only.
If F has a homomorphism to H and beta(H,w) <= 1/50 for all weights w, then the same holds for F (Lemma 2 of DRAFT_PROOF.md, weighted form).
Every homomorphism printed here was found by a backtracking search and is then checked edge by edge.
Earlier work: Andrasfai graphs (arXiv:1609.05712), alpha >= 2/5, so Petersen (arXiv:2104.09406, Cor. 3.7),
Clebsch graph (Reznikov, hexagon:2612.03191), a 13-vertex graph (Left to Solve, step Erdos128.erdos_128.R2.H2.R2.H2.R1.H1),
hosts with at most 11 vertices and one with 12 (Nunez Gallego-Albertos, companion 3)."""
import glob, itertools, json, lzma, os, sys
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); sys.dont_write_bytecode = True
import enumerate_cores as E, named_graphs as N

# integer weights on which every independent set has less than 2/5 of the total, so Razborov's Corollary 3.7 does not cover the graph
WITNESS = {
    "k12_2628806b": [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1],
    "k12_bed11a28": [2, 1, 2, 1, 2, 1, 1, 1, 2, 2, 1, 1],
    "k12_d93a61c4": [1, 1, 2, 2, 1, 1, 3, 2, 3, 2, 1, 1],
    "k12_e66c067a": [1, 1, 2, 1, 1, 1, 1, 1, 2, 1, 1, 1],
    "k13_00e86e13": [1, 2, 2, 2, 1, 1, 3, 2, 1, 3, 2, 2, 1],
    "k13_04a8b07c": [1, 2, 1, 2, 1, 3, 1, 2, 1, 3, 1, 1, 1],
    "k13_0b892f68": [0, 1, 1, 1, 0, 1, 0, 1, 1, 1, 0, 0, 1],
    "k13_0c1341ce": [1, 2, 2, 2, 1, 1, 3, 2, 2, 3, 1, 2, 1],
    "k13_20f78333": [2, 2, 2, 1, 1, 2, 3, 2, 2, 2, 2, 1, 1],
    "k13_2376ea1e": [2, 3, 1, 1, 1, 2, 3, 1, 1, 3, 3, 1, 1],
    "k13_3f150010": [1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1],
    "k13_4611cd96": [1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1],
    "k13_49a80161": [1, 1, 2, 1, 1, 2, 1, 1, 3, 1, 1, 1, 1],
    "k13_61b96c64": [1, 1, 1, 1, 1, 1, 3, 1, 1, 3, 1, 1, 1],
    "k13_6bec6752": [1, 1, 1, 1, 1, 1, 2, 1, 1, 2, 1, 1, 1],
    "k13_7388ef5b": [1, 2, 1, 2, 2, 2, 1, 1, 1, 3, 2, 1, 1],
    "k13_851e41f5": [2, 2, 1, 1, 1, 2, 2, 1, 1, 2, 2, 2, 1],
    "k13_917c2073": [4, 3, 2, 3, 2, 2, 3, 4, 2, 2, 5, 5, 4],
    "k13_93648bca": [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1],
    "k13_b5746117": [1, 2, 2, 1, 2, 1, 1, 2, 2, 2, 1, 2, 2],
    "k13_c4284cd4": [1, 1, 1, 1, 1, 1, 1, 3, 1, 3, 1, 1, 1],
    "k13_cc759c42": [1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1],
    "k13_da8e58f1": [2, 1, 2, 1, 1, 2, 1, 2, 1, 2, 2, 2, 1],
    "k13_f3488bf9": [2, 2, 1, 1, 1, 2, 2, 1, 2, 1, 2, 2, 1],
    "k13_f5a2aa73": [2, 1, 1, 5, 4, 1, 1, 4, 1, 1, 5, 2, 2],
    "k13_f767b11e": [1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 2, 2, 1],
}

def edges(A): return [(u, v) for u in range(len(A)) for v in range(u) if A[u] >> v & 1]
def hom(A, B, injective=False):
    """a homomorphism A -> B as a list, or None; vertices are placed in a connected order"""
    n = len(A); order = [0]
    while len(order) < n: order.append(max((v for v in range(n) if v not in order), key=lambda v: (sum(A[v] >> u & 1 for u in order), -v)))
    f = [-1] * n
    def go(i):
        if i == n: return True
        v = order[i]; c = (1 << len(B)) - 1
        for u in order[:i]:
            if A[v] >> u & 1: c &= B[f[u]]
            if injective: c &= ~(1 << f[u])
        while c:
            f[v] = (c & -c).bit_length() - 1; c &= c - 1
            if go(i + 1): return True
        f[v] = -1; return False
    return list(f) if go(0) else None
def checked(A, B, f): return f is not None and all(B[f[u]] >> f[v] & 1 for u, v in edges(A))
def independence(A, w):
    def go(P): return 0 if not P else max(go(P & (P - 1)), w[(P & -P).bit_length() - 1] + go(P & (P - 1) & ~A[(P & -P).bit_length() - 1]))
    return go((1 << len(A)) - 1)
def isomorphic(A, B):
    f = hom(A, B, True) if len(A) == len(B) and len(edges(A)) == len(edges(B)) else None
    return f if checked(A, B, f) and len(set(f)) == len(A) else None

def left_to_solve():
    """transcribed from the Lean statement H1: Sum.inl p -> p (0..4), Sum.inr t -> 5 + t (0..7)"""
    def adj(x, y):
        if x < 5 and y < 5: return 2 <= (y + 5 - x) % 5 <= 3
        if x < 5: t = y - 5; return (t in (0, 3) and x < 2) or (t in (4, 1) and 2 <= x < 4) or (t in (2, 5) and 4 <= x)
        if y < 5: return adj(y, x)
        a, b = x - 5, y - 5
        return (a < 6 and b < 6 and ((a + 1) % 6 == b or (b + 1) % 6 == a)) or (a == 6 and b in (0, 4, 2, 7)) or (b == 6 and a in (0, 4, 2, 7)) \
            or (a == 7 and b in (3, 1, 5, 6)) or (b == 7 and a in (3, 1, 5, 6))
    M = [sum(1 << y for y in range(13) if adj(x, y)) for x in range(13)]
    assert all((M[x] >> y & 1) == (M[y] >> x & 1) for x in range(13) for y in range(13)); return M

def main():
    L = left_to_solve(); f = isomorphic(L, N.vega(2)); print("Left to Solve graph:", len(L), "vertices,", len(edges(L)), "edges, triangle-free:", N.triangle_free(L), "| isomorphism to Upsilon_2:", f)
    for S in ((0, 2, 4, 7), (1, 3, 5, 6)): print("  the set", S, "of the hypothesis is independent:", all(not L[5 + a] >> (5 + b) & 1 for a, b in itertools.combinations(S, 2)))
    nunez = [2224, 2752, 960, 3584, 1793, 833, 1062, 1031, 2100, 62, 216, 267]
    andr = lambda i: N.from_edges(range(3 * i - 1), [(a, b) for a in range(3 * i - 1) for b in range(a) if i <= a - b <= 2 * i - 1])
    T = [("Andrasfai", andr(4)), ("Petersen", N.petersen()), ("Clebsch", N.clebsch()), ("Upsilon_2", L)]; rest = []; cnt = {}
    for fn in sorted(glob.glob(os.path.join(here, "certificates", "*.xz")), key=lambda s: (len(os.path.basename(s)), s)):
        A = E.from_g6(json.loads(lzma.open(fn, "rt").readline())["core"]); why = [n for n, H in T if checked(A, H, hom(A, H))]
        if len(A) <= 11: why.append("claimed: Nunez, order <= 11")
        if isomorphic(A, nunez): why.append("claimed: Nunez, 12 vertices")
        for y in why: cnt[y] = cnt.get(y, 0) + 1
        print("%2d %-24s %s" % (len(A), os.path.basename(fn), "; ".join(why) or "-"))
        if not why:
            rest.append(os.path.basename(fn)); w = WITNESS[os.path.basename(fn)[:-9]]
            assert len(w) == len(A) and min(w) >= 0 and 5 * independence(A, w) < 2 * sum(w), "bad witness " + fn
    print(cnt); print("no earlier source found:", len(rest), "(12 vertices: %d, 13 vertices: %d)" % tuple(sum(r.startswith(p) for r in rest) for p in ("k12", "k13")))
    print("each of them has weights without an independent set of 2/5 of the total, so Razborov's corollary does not cover it either")
if __name__ == "__main__": main()
