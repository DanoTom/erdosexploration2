#!/usr/bin/env python3
"""verify_vega.py -- exact verifier for the certificate about Vega graphs of every index (see README.md in this folder).

Standard library only, integers only. Shares no code with the search programs in src/.

What is checked. The variables are 14 block masses w_0..w_13 >= 0 and 6 numbers e_0..e_5 >= 0 of degree 2.
  blocks 0..7   : the outer vertices a b c u v w x y
  blocks 8..13  : R0 R1 T0 T1 U0 U1 (inner types r,t,u coded 0,1,2; level part 0 or 1): block 8+2*type+part
  e_{3*part+k}  : weight of the edges between type k and type k+1 (mod 3) inside a level part
The certificate cuts the cone given by the root forms into cells, and in each cell it proves that one of the listed halves
costs at most s^2/50. The meaning of every object is proved in DRAFT_PROOF.md; here only the algebra is checked.

usage: verify_vega.py DIR [--jobs N]        verify all part files of DIR
       verify_vega.py --selftest DIR        altered copies must be rejected"""
import sys, os, json, lzma, itertools, copy, glob
from multiprocessing import Pool

class Reject(Exception): pass
def need(c, msg):
    if not c: raise Reject(msg)

# ------------------------------------------------------------------ the structure, from its definition
OUTER = "abcuvwxy"; n = 14; NE = 6
TYPE = {"a": 0, "u": 0, "b": 1, "v": 1, "c": 2, "w": 2}          # the inner type to which an outer vertex is joined
def outer_adjacent(p, q):
    s = {p, q}
    if s == {"x", "y"}: return True
    if "x" in s: return bool(s & set("abc"))
    if "y" in s: return bool(s & set("uvw"))
    return len(s & set("abc")) == 1 and TYPE[p] != TYPE[q]        # one of a,b,c and one of u,v,w with different types
def block(typ, part): return 8 + 2 * (typ % 3) + part
FULL = [[False] * n for _ in range(n)]                            # completely joined blocks
PAIR = {}                                                         # (block of type k, block of type k+1), same part -> index of e
for i in range(8):
    for j in range(8):
        if i != j: FULL[i][j] = outer_adjacent(OUTER[i], OUTER[j])
    if OUTER[i] in TYPE:
        for part in (0, 1): FULL[i][block(TYPE[OUTER[i]], part)] = FULL[block(TYPE[OUTER[i]], part)][i] = True
for k in range(3):                                                # inner rule: x before y are joined iff type(y) = type(x)+1
    FULL[block(k, 0)][block(k + 1, 1)] = FULL[block(k + 1, 1)][block(k, 0)] = True
    for part in (0, 1): PAIR[block(k, part), block(k + 1, part)] = 3 * part + k
def touch(i, j): return FULL[i][j] or (i, j) in PAIR or (j, i) in PAIR
def partial(i, j): return PAIR.get((i, j), PAIR.get((j, i)))      # index of e, or None
IDX = {}
_c = 0
for i in range(n):
    for j in range(i, n): IDX[i, j] = IDX[j, i] = _c; _c += 1
NM = _c; SIZE = NM + NE
SQUARE = [0] * SIZE                                               # coefficients of s^2
for i in range(n):
    for j in range(i, n): SQUARE[IDX[i, j]] = 1 if i == j else 2

def add_product(v, g, h, c):                                      # v += c * (g.w)(h.w)
    for i, x in enumerate(g):
        if x:
            x *= c
            for j, y in enumerate(h):
                if y: v[IDX[i, j]] += x * y
def add_row(v, i, row, c):                                        # v += c * w_i (row.w)
    for j, y in enumerate(row):
        if y: v[IDX[i, j]] += c * y

# ------------------------------------------------------------------ the unconditional quadratic inequalities C >= 0
def outer_pairs(k):                                               # the three outer pairs used with inner type k
    A, U = [z for z in "abcuvw" if TYPE[z] == k]                  # A in abc, U in uvw
    return [(A, U), (A, "y"), (U, "x")]
def inequalities():
    L = []
    for part in (0, 1):                                           # 0..5: e <= product of the two masses
        for k in range(3):
            v = [0] * SIZE; v[IDX[block(k, part), block(k + 1, part)]] = 1; v[NM + 3 * part + k] = -1; L.append(v)
    for k in range(3):
        for part in (0, 1):
            i = block(k, part)
            for Z in outer_pairs(k):                              # inner neighbourhood of a point of the block, plus Z
                row = [2] * n
                for z in Z: row[OUTER.index(z)] -= 5
                for t in range(8, n):
                    if FULL[i][t]: row[t] -= 5
                v = [0] * SIZE; add_row(v, i, row, 1)
                for pr, e in PAIR.items():
                    if i in pr: v[NM + e] -= 5
                L.append(v)
            for step in (1, -1):                                  # the later (earlier) points of type k and the earlier (later) points of type k+step
                later = [p for p in (0, 1) if (p > part if step == 1 else p < part)]
                e = partial(i, block(k + step, part))
                for Z in outer_pairs((k - step) % 3):
                    row = [4] * n; row[i] -= 5
                    for p in later: row[block(k, p)] -= 10
                    for p in (0, 1):
                        if p not in later: row[block(k + step, p)] -= 10
                    for z in Z: row[OUTER.index(z)] -= 10
                    v = [0] * SIZE; add_row(v, i, row, 1); v[NM + e] += 10; L.append(v)
    for part in (0, 1):                                           # Mantel inside a level part
        g = [0] * n
        for k in range(3): g[block(k, part)] = 1
        v = [0] * SIZE; add_product(v, g, g, 1)
        for k in range(3): v[NM + 3 * part + k] = -4
        L.append(v)
    return L
INEQ = inequalities()

def triple(part, k, q1, q2, s1, s2):
    """blocks A,B,D of types k,k+1,k+2; valid when q2*A <= q1*D and s2*B <= s1*D:
       q2 s2 (AB - e_AB) + q1 s2 (BD - e_BD) + s1 q2 (DA - e_DA) >= q2 s2 AB. Returns (inequality, two linear conditions)"""
    A, B, D = (block(k + t, part) for t in range(3)); v = [0] * SIZE
    v[NM + partial(A, B)] -= q2 * s2
    v[IDX[B, D]] += q1 * s2; v[NM + partial(B, D)] -= q1 * s2
    v[IDX[D, A]] += s1 * q2; v[NM + partial(D, A)] -= s1 * q2
    f = [0] * n; f[D] = q1; f[A] = -q2; g = [0] * n; g[D] = s1; g[B] = -s2
    return v, [f, g]

# ------------------------------------------------------------------ costs, multiplied by 200
def half_cost(T, p, code):
    """200 * upper bound for the cost of the half that takes the blocks of T completely and the mass rem = s/2 - w(T) from block p,
    in proportion. Returns (coefficients, linear conditions that must be >= 0 on the cell)."""
    v = [0] * SIZE
    if T == -1:                                                   # f = w/2
        need(p == -1 and code == 0, "bad strategy")
        for i in range(n):
            for j in range(i): v[IDX[i, j]] += 50 * FULL[i][j]
        for e in range(NE): v[NM + e] += 50
        return v, []
    need(0 <= T < 1 << n and 0 <= p < n and not T >> p & 1 and 0 <= code < 16, "bad strategy")
    In = [i for i in range(n) if T >> i & 1]; tworem = [1 - 2 * (i in In) for i in range(n)]
    for i, j in itertools.combinations(In, 2):
        if FULL[i][j]: v[IDX[i, j]] += 200
        elif partial(i, j) is not None: v[NM + partial(i, j)] += 200
    cond = [tworem, [2 * (i in In or i == p) - 1 for i in range(n)]]
    mid = [x - (i == p) for i, x in enumerate(tworem)]            # 2 rem - w_p
    used = 0
    for u in In:
        if FULL[p][u]: add_row(v, u, tworem, 100)                 # rem * w_u
        elif partial(p, u) is not None:
            c = code & 3 if (p, u) in PAIR else code >> 2; used |= 3 if (p, u) in PAIR else 12
            if c == 0: add_row(v, u, tworem, 100)                 # theta e <= rem w_u
            elif c == 1: v[NM + partial(p, u)] += 200             # theta e <= e
            else:
                v[NM + partial(p, u)] += 100                      # theta <= 1/2: theta e <= e/2
                if c == 3: add_row(v, u, mid, 100)                # theta >= 1/2: theta e <= e/2 + (rem - w_p/2) w_u
                need(len(cond) == 2 or cond[2] == ([-x for x in mid] if c == 2 else mid), "contradictory conditions")
                if len(cond) == 2: cond.append([-x for x in mid] if c == 2 else mid)
    need(code & ~used == 0, "unused code")
    return v, cond
def order_cost(O, order):
    """200 * (s^2/50 + (1/5) (w(S) (3s/10 - w(O)) - I)), S = set of the circular order, I = lower bound for the integral of g."""
    need(len(order) >= 1 and len(set(order)) == len(order) and all(0 <= i < n for i in order) and 0 <= O < 1 << n, "bad order")
    OO = [i for i in range(n) if O >> i & 1]
    need(not any(touch(i, j) for i in OO for j in OO + order) and not set(OO) & set(order), "the free set is not free")
    v = [4 * x for x in SQUARE]; row = [12 - 40 * (j in OO) for j in range(n)]
    for i in order: add_row(v, i, row, 1)
    for a, p in enumerate(order):
        v[IDX[p, p]] -= 20; between = []
        for j in order[a + 1:] + order[:a]:
            if any(touch(b, j) for b in between) or FULL[p][j] or (j, p) in PAIR: break
            v[IDX[p, j]] -= 40
            if (p, j) in PAIR: v[NM + PAIR[p, j]] += 40; break    # only the points of j before the point of p
            between.append(j)
    return v, [[2 * (i in OO or i in order) - 1 for i in range(n)]]

# ------------------------------------------------------------------ checks
def ints(x): return type(x) is int or (type(x) is list and all(ints(y) for y in x))
def prove(terms, target, G):
    """terms = [d,[a,m],...]: d*target - sum m G[a] has nonnegative coefficients, d>0, m>=0: so target >= 0 on the cell"""
    need(type(terms) is list and terms and type(terms[0]) is int and terms[0] > 0, "bad proof of a condition")
    r = [terms[0] * t for t in target]
    for t in terms[1:]:
        need(type(t) is list and len(t) == 2, "bad proof of a condition"); a, m = t
        need(type(a) is int and type(m) is int and m >= 0 and 0 <= a < len(G), "bad multiplier")
        for i, x in enumerate(G[a]): r[i] -= m * x
    need(min(r) >= 0, "a condition is not proved on the cell")
def check_leaf(G, L, K=50):
    need(ints([v for k, v in L.items() if k != "p"]) and set(L) <= set("pDsomhcq") and type(L["D"]) is int and L["D"] > 0, "bad leaf")
    need(all(type(L[k]) is list and all(type(t) is list for t in L[k]) for k in L if k not in "pD"), "bad leaf")
    acc = [0] * SIZE; total = 0
    def plus(v, c):
        need(c >= 0, "negative multiplier")
        for i, x in enumerate(v):
            if x: acc[i] += c * x
    for t in L.get("s", []):
        need(len(t) >= 4, "bad strategy"); v, cond = half_cost(*t[:3]); need(len(t) == 4 + len(cond), "bad strategy")
        for c, pr in zip(cond, t[4:]): prove(pr, c, G)
        plus(v, t[3]); total += t[3]
    for t in L.get("o", []):
        need(len(t) == 4 and type(t[1]) is list and all(type(x) is int for x in t[1]), "bad order"); v, cond = order_cost(t[0], t[1]); prove(t[3], cond[0], G)
        plus(v, t[2]); total += t[2]
    need(4 * total == L["D"], "the weights do not add up to 1")
    for t in L.get("m", []):
        need(len(t) == 9 and t[0] in (0, 1) and t[1] in (0, 1, 2) and all(type(x) is int and x > 0 for x in t[2:6]), "bad triple")
        v, cond = triple(*t[:6]); prove(t[7], cond[0], G); prove(t[8], cond[1], G); plus(v, 50 * t[6])
    for t in L.get("h", []): need(len(t) == 2 and 0 <= t[0] < len(INEQ), "bad inequality"); plus(INEQ[t[0]], 50 * t[1])
    for t in L.get("c", []):
        need(len(t) == 3 and 0 <= t[0] < len(G) and 0 <= t[1] < len(G) and t[2] >= 0, "bad product"); add_product(acc, G[t[0]], G[t[1]], 50 * t[2])
    for t in L.get("q", []): need(len(t) == n + 1 and t[0] >= 0, "bad square"); add_product(acc, t[1:], t[1:], 50 * t[0])
    # (s^2/50) - (weighted costs) - (nonnegative terms) must have nonnegative coefficients
    need(all(50 * L["D"] * x >= K * a for x, a in zip(SQUARE, acc)), "negative coefficient")

def group():
    """type permutations (the odd ones reverse the levels) and the exchange of the sides abc|x and uvw|y, as maps of the blocks"""
    res = []
    for perm in itertools.permutations(range(3)):
        odd = perm in ((1, 0, 2), (0, 2, 1), (2, 1, 0))
        for swap in (0, 1):
            g = []
            for z in OUTER:
                if z in "xy": g.append(OUTER.index(z if not swap else "xy".replace(z, "")))
                else: g.append(OUTER.index(("abc" if (z in "abc") != bool(swap) else "uvw")[perm[TYPE[z]]]))
            for k in range(3):
                for part in (0, 1): g.append(block(perm[k], part ^ odd))
            need(sorted(g) == list(range(n)) and all(FULL[i][j] == FULL[g[i]][g[j]] for i in range(n) for j in range(n)), "internal: group")
            need({frozenset((g[i], g[j])) for i, j in PAIR} == {frozenset(p) for p in PAIR}, "internal: group")
            res.append(g)
    return res
def check_root(root):
    need(type(root) is list and ints(root) and len(root) >= n and all(type(g) is list and len(g) == n for g in root), "bad root")
    for i in range(n): need(root[i] == [int(i == j) for j in range(n)], "bad coordinate form")
    cut = [0] * 8 + [2 * ((i - 8) % 2) - 1 for i in range(8, n)]  # inner mass of part 1 minus inner mass of part 0 (it is 0)
    sym = []
    for g in root[n:]:
        if set(g) <= {2, -3}:
            I = [i for i in range(n) if g[i] == -3]; need(not any(touch(i, j) for i in I for j in I), "root set not independent")
        elif g in (cut, [-x for x in cut]): pass
        else: need(sorted(g) == [-1] + [0] * (n - 2) + [1], "unknown root form"); sym.append((g.index(1), g.index(-1)))
    H = group(); reps = []
    for a, b in sym:
        if a not in reps: reps.append(a)
    for a in reps:                                                # chain of pointwise stabilisers
        orbit = {g[a] for g in H}; need(all(b in orbit for x, b in sym if x == a), "symmetry form not justified"); H = [g for g in H if g[a] == a]

def no_floats(x): raise Reject("floating-point number in the file")
def no_dup(p): need(len({k for k, _ in p}) == len(p), "duplicate key"); return dict(p)
def load(fn):
    with lzma.open(fn, "rt") as f: return [json.loads(l, parse_float=no_floats, parse_constant=no_floats, object_pairs_hook=no_dup) for l in f]
def check_part(recs, root, top, K=50):
    """recs: records of one subtree; top: splits of the first levels. Returns (path of the subtree, number of leaves)."""
    node = {}
    for r in recs:
        need(type(r) is dict and type(r.get("p")) is str and set(r["p"]) <= {"0", "1"} and r["p"] not in node, "bad or duplicate path"); node[r["p"]] = r
    need(node, "empty part"); start = min(node, key=len); G = [list(g) for g in root]
    for d, ch in enumerate(start):
        need(start[:d] in top, "missing split above the part"); h = top[start[:d]]; G.append(h if ch == "0" else [-x for x in h])
    leaves = seen = 0; stack = [(start, G)]
    while stack:
        p, G = stack.pop(); need(p in node, "missing cell " + p); r = node[p]; seen += 1
        if "h" in r and set(r) == {"p", "h"}:
            h = r["h"]; need(type(h) is list and len(h) == n and all(type(x) is int for x in h), "bad split")
            stack.append((p + "0", G + [h])); stack.append((p + "1", G + [[-x for x in h]]))
        else: check_leaf(G, r, K); leaves += 1
    need(seen == len(node), "unreachable cells"); return start, leaves
def read_top(d):
    recs = load(os.path.join(d, "top.jsonl.xz")); need(recs and type(recs[0]) is dict and set(recs[0]) == {"root"}, "bad header"); check_root(recs[0]["root"]); top = {}
    for r in recs[1:]:
        need(type(r) is dict and set(r) == {"p", "h"} and type(r["p"]) is str and set(r["p"]) <= {"0", "1"} and r["p"] not in top and type(r["h"]) is list and len(r["h"]) == n and all(type(x) is int for x in r["h"]), "bad top split"); top[r["p"]] = r["h"]
    return recs[0]["root"], top
def job(a):
    fn, root, top = a
    try: return (fn, True) + check_part(load(fn), root, top)
    except Reject as e: return fn, False, str(e), 0
    except Exception as e: return fn, False, "malformed (%s: %s)" % (type(e).__name__, e), 0
def covers(starts, top):
    """the parts are exactly the open ends of the tree formed by the top splits"""
    S = set(starts); used = set()
    def go(p):
        if p in S: S.discard(p); return True
        if p not in top: return False
        used.add(p); return go(p + "0") and go(p + "1")
    return len(starts) == len(set(starts)) and go("") and not S and used == set(top)
def verify_dir(d, jobs=None):
    try: root, top = read_top(d)
    except Reject as e: print("REJECT top:", e); return False
    files = sorted(glob.glob(os.path.join(d, "part-*.jsonl.xz"))); ok = bool(files); starts = []; total = 0
    with Pool(jobs) as P:
        for fn, good, info, leaves in P.imap_unordered(job, [(f, root, top) for f in files]):
            if good: starts.append(info); total += leaves
            else: ok = False; print("REJECT %s: %s" % (os.path.basename(fn), info), flush=True)
    if ok and not covers(starts, top): ok = False; print("REJECT: the parts do not cover the root cell")
    print("%s: %d parts, %d leaves, %d root forms" % ("ACCEPT" if ok else "REJECT", len(files), total, len(root))); return ok

def selftest(d):
    root, top = read_top(d); files = sorted(glob.glob(os.path.join(d, "part-*.jsonl.xz")), key=os.path.getsize); allok = True
    sample = next(r for r in (load(f) for f in files) if all(any(k in x for x in r) for k in "somhc")); check_part(sample, root, top); print("  genuine part accepted")
    def leafs(L): return [r for r in L if "D" in r]
    def one(L, k): return next(r for r in leafs(L) if k in r)
    def t_constant(L, R): return 51
    def t_missing(L, R): L.remove(leafs(L)[0])
    def t_weight(L, R): leafs(L)[0]["D"] *= 2
    def t_product(L, R): r = one(L, "c"); r["c"][0][2] += r["D"]
    def t_negative(L, R): r = one(L, "h"); r["h"][0][1] = -r["h"][0][1]
    def t_condition(L, R): r = one(L, "o"); r["o"][0][3] = [1]
    def t_triple(L, R): r = one(L, "m"); r["m"][0][3] *= 3
    def t_order(L, R): r = one(L, "o"); o = r["o"][0][1]; o[0], o[1] = o[1], o[0]
    def t_index(L, R): r = one(L, "h"); r["h"][0][0] = (r["h"][0][0] + 1) % 6 + 6 * (r["h"][0][0] < 6)
    def t_float(L, R): leafs(L)[0]["D"] = float(leafs(L)[0]["D"])
    def t_root(L, R): g = next(g for g in R if -3 in g); g[g.index(2)] = -3
    def t_symmetry(L, R): g = [0] * n; g[8] = 1; g[6] = -1; R.append(g)
    for name, t in [(k, v) for k, v in locals().items() if k.startswith("t_")]:
        L = copy.deepcopy(sample); R = copy.deepcopy(root); K = t(L, R) or 50
        try: check_root(R); check_part(L, R, top, K); print("  %-12s NOT rejected" % name); allok = False
        except Reject as e: print("  %-12s rejected (%s)" % (name[2:], e))
    starts = [min((r["p"] for r in load(f)), key=len) for f in files]
    good = covers(starts, top); bad = covers(starts[1:], top) or covers(starts + starts[:1], top); print("  cover test:", good and not bad); return allok and good and not bad

if __name__ == "__main__":
    if sys.argv[1] == "--selftest": sys.exit(0 if selftest(sys.argv[2]) else 1)
    sys.exit(0 if verify_dir(sys.argv[1], int(sys.argv[3]) if "--jobs" in sys.argv else None) else 1)
