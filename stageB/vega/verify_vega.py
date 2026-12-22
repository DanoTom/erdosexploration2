#!/usr/bin/env python3
"""verify_vega.py -- exact verifier for the certificate about Vega graphs of every index (see README.md in this folder).

Standard library only, integers only. Shares no code with the search programs in src/.

What is checked. There are 26 variables, all >= 0:
  w_0..w_7      masses of the outer vertices a b c u v w x y
  w_8..w_13     masses of R0 R1 T0 T1 U0 U1 (inner types r,t,u coded 0,1,2; level part 0 or 1): block 8+2*type+part
  z_14..z_25    mean degrees: for P=(type k, part j) and Q=(type k+1, part j), with i=14+2*(3j+k),
                z_i = mean over the points of P of the mass of the neighbours in Q, z_{i+1} = the same with P and Q exchanged
The certificate cuts the cone given by the root forms into cells, and in each cell it proves that one of the listed halves
costs at most s^2/50. The meaning of every object is proved in DRAFT_PROOF.md; here only the algebra is checked.

usage: verify_vega.py DIR [--jobs N]        verify all part files of DIR
       verify_vega.py --selftest DIR        altered copies must be rejected"""
import sys, os, json, lzma, itertools, copy, glob, math
from concurrent.futures import ProcessPoolExecutor, as_completed

class Reject(Exception): pass
def need(c, msg):
    if not c: raise Reject(msg)

# ------------------------------------------------------------------ the structure, from its definition
OUTER = "abcuvwxy"; n = 14; V = 26
TYPE = {"a": 0, "u": 0, "b": 1, "v": 1, "c": 2, "w": 2}          # the inner type to which an outer vertex is joined
def outer_adjacent(p, q):
    s = {p, q}
    if s == {"x", "y"}: return True
    if "x" in s: return bool(s & set("abc"))
    if "y" in s: return bool(s & set("uvw"))
    return len(s & set("abc")) == 1 and TYPE[p] != TYPE[q]        # one of a,b,c and one of u,v,w with different types
def block(typ, part): return 8 + 2 * (typ % 3) + part
FULL = [[False] * n for _ in range(n)]                            # completely joined blocks
PAIR = {}; DEG = {}                                               # (block of type k, block of type k+1), same part -> index of z; DEG[P,Q] = index of the mean degree from P to Q
for i in range(8):
    for j in range(8):
        if i != j: FULL[i][j] = outer_adjacent(OUTER[i], OUTER[j])
    if OUTER[i] in TYPE:
        for part in (0, 1): FULL[i][block(TYPE[OUTER[i]], part)] = FULL[block(TYPE[OUTER[i]], part)][i] = True
for k in range(3):                                                # inner rule: x before y are joined iff type(y) = type(x)+1
    FULL[block(k, 0)][block(k + 1, 1)] = FULL[block(k + 1, 1)][block(k, 0)] = True
    for part in (0, 1):
        P, Q = block(k, part), block(k + 1, part); PAIR[P, Q] = DEG[P, Q] = 14 + 2 * (3 * part + k); DEG[Q, P] = DEG[P, Q] + 1
def touch(i, j): return FULL[i][j] or (i, j) in DEG
IDX = {}
_c = 0
for i in range(V):
    for j in range(i, V): IDX[i, j] = IDX[j, i] = _c; _c += 1
SIZE = _c
SQUARE = [0] * SIZE                                               # coefficients of s^2, s = w_0+...+w_13
for i in range(n):
    for j in range(i, n): SQUARE[IDX[i, j]] = 1 if i == j else 2
def edges(i, j): P, Q = (i, j) if (i, j) in PAIR else (j, i); return IDX[P, DEG[P, Q]]    # monomial w_P z = weight of the edges between P and Q

def add_product(v, g, h, c):                                      # v += c * (g.w)(h.w)
    for i, x in enumerate(g):
        if x:
            x *= c
            for j, y in enumerate(h):
                if y: v[IDX[i, j]] += x * y
def add_row(v, i, row, c):                                        # v += c * w_i (row.w)
    for j, y in enumerate(row):
        if y: v[IDX[i, j]] += c * y

# ------------------------------------------------------------------ linear inequalities: mean degrees
def primitive(f): g = math.gcd(*f); return tuple(x // g for x in f) if g else tuple(f)
def outer_pairs(k):                                               # the three outer pairs used with inner type k
    A, U = [z for z in "abcuvw" if TYPE[z] == k]                  # A in abc, U in uvw
    return [(A, U), (A, "y"), (U, "x")]
def mean_forms():
    L = set()
    for (P, Q), d in DEG.items(): f = [0] * V; f[Q] = 1; f[d] = -1; L.add(tuple(f))      # a mean degree is at most the mass
    for k in range(3):
        for part in (0, 1):
            i = block(k, part)
            for Z in outer_pairs(k):                              # 2s - 5 (inner neighbourhood of a point of the block, plus Z), mean over the block
                f = [2] * n + [0] * (V - n)
                for z in Z: f[OUTER.index(z)] -= 5
                for t in range(8, n):
                    if FULL[i][t]: f[t] -= 5
                    if (i, t) in DEG: f[DEG[i, t]] -= 5
                L.add(primitive(f))
            for step in (1, -1):                                  # the later (earlier) points of type k and the earlier (later) points of type k+step
                later = [p for p in (0, 1) if (p > part if step == 1 else p < part)]; other = block(k + step, part)
                for Z in outer_pairs((k - step) % 3):             # 4s - 5 w_i - 10 (the rest)
                    f = [4] * n + [0] * (V - n); f[i] -= 5
                    for p in later: f[block(k, p)] -= 10
                    for p in (0, 1):
                        if p not in later: f[block(k + step, p)] -= 10
                    f[DEG[i, other]] += 10
                    for z in Z: f[OUTER.index(z)] -= 10
                    L.add(primitive(f))
    return L
MEAN = mean_forms()

# ------------------------------------------------------------------ quadratic relations C >= 0
def relations():
    L = []
    for part in (0, 1):                                           # Mantel inside a level part: (R+T+U)^2 >= 4 (edges)
        g = [0] * V
        for k in range(3): g[block(k, part)] = 1
        v = [0] * SIZE; add_product(v, g, g, 1)
        for k in range(3): v[edges(block(k, part), block(k + 1, part))] -= 4
        L.append(v)
    for part in (0, 1):                                           # both mean degrees count the same edges
        for k in range(3):
            P, Q = block(k, part), block(k + 1, part)
            for sign in (1, -1): v = [0] * SIZE; v[IDX[P, DEG[P, Q]]] += sign; v[IDX[Q, DEG[Q, P]]] -= sign; L.append(v)
    for part in (0, 1):                                           # no triangle A,B,D: 2AB >= e_AB + A z(D->B) + B z(D->A)
        for k in range(3):
            A, B, D = (block(k + t, part) for t in range(3)); v = [0] * SIZE
            v[IDX[A, B]] += 2; v[edges(A, B)] -= 1; v[IDX[A, DEG[D, B]]] -= 1; v[IDX[B, DEG[D, A]]] -= 1; L.append(v)
    return L
INEQ = relations()

# ------------------------------------------------------------------ costs, multiplied by 200
def half_cost(T, p):
    """200 * cost of the half that takes the blocks of T completely and the mass rem = s/2 - w(T) from block p, in proportion.
    Returns (coefficients, linear conditions that must be >= 0 on the cell)."""
    v = [0] * SIZE
    if T == -1:                                                   # f = w/2
        need(p == -1, "bad strategy")
        for i in range(n):
            for j in range(i):
                if FULL[i][j]: v[IDX[i, j]] += 50
                elif touch(i, j): v[edges(i, j)] += 50
        return v, []
    need(0 <= T < 1 << n and 0 <= p < n and not T >> p & 1, "bad strategy")
    In = [i for i in range(n) if T >> i & 1]; tworem = [1 - 2 * (i in In) for i in range(n)] + [0] * (V - n)
    for i, j in itertools.combinations(In, 2):
        if FULL[i][j]: v[IDX[i, j]] += 200
        elif touch(i, j): v[edges(i, j)] += 200
    for u in In:
        if FULL[p][u]: add_row(v, u, tworem, 100)                 # rem * w_u
        elif touch(p, u): add_row(v, DEG[p, u], tworem, 100)      # rem * (mean degree from p to u)
    return v, [tworem, [2 * (i in In or i == p) - 1 for i in range(n)] + [0] * (V - n)]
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
            if (p, j) in PAIR: v[edges(p, j)] += 40; break    # only the points of j before the point of p
            between.append(j)
    return v, [[2 * (i in OO or i in order) - 1 for i in range(n)] + [0] * (V - n)]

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
    need(ints([v for k, v in L.items() if k != "p"]) and set(L) <= set("pDsohcqd") and type(L["D"]) is int and L["D"] > 0, "bad leaf")
    need(all(type(L[k]) is list and all(type(t) is list for t in L[k]) for k in L if k not in "pD"), "bad leaf")
    acc = [0] * SIZE; total = 0
    def plus(v, c):
        need(c >= 0, "negative multiplier")
        for i, x in enumerate(v):
            if x: acc[i] += c * x
    for t in L.get("s", []):
        need(len(t) >= 3, "bad strategy"); v, cond = half_cost(*t[:2]); need(len(t) == 3 + len(cond), "bad strategy")
        for c, pr in zip(cond, t[3:]): prove(pr, c, G)
        plus(v, t[2]); total += t[2]
    for t in L.get("o", []):
        need(len(t) == 4 and type(t[1]) is list and all(type(x) is int for x in t[1]), "bad order"); v, cond = order_cost(t[0], t[1]); prove(t[3], cond[0], G)
        plus(v, t[2]); total += t[2]
    need(4 * total == L["D"], "the weights do not add up to 1")
    for t in L.get("h", []): need(len(t) == 2 and 0 <= t[0] < len(INEQ), "bad inequality"); plus(INEQ[t[0]], 50 * t[1])
    for t in L.get("c", []):
        need(len(t) == 3 and 0 <= t[0] < len(G) and 0 <= t[1] < len(G) and t[2] >= 0, "bad product"); add_product(acc, G[t[0]], G[t[1]], 50 * t[2])
    for t in L.get("d", []):                                      # (a linear form with a proof that it is >= 0 on the cell) * (a form of the cell)
        need(len(t) == 4 and type(t[0]) is list and len(t[0]) == V and type(t[2]) is int and 0 <= t[2] < len(G) and type(t[3]) is int and t[3] >= 0, "bad derived product")
        prove(t[1], t[0], G); add_product(acc, t[0], G[t[2]], 50 * t[3])
    for t in L.get("q", []): need(len(t) == V + 1 and all(type(x) is int for x in t) and t[0] >= 0, "bad square"); add_product(acc, t[1:], t[1:], 50 * t[0])
    # (s^2/50) - (weighted costs) - (nonnegative terms) must have nonnegative coefficients
    need(all(50 * L["D"] * x >= K * a for x, a in zip(SQUARE, acc)), "negative coefficient")

def check_empty(G, L):
    """a nonnegative combination of the forms of the cell is negative in every coordinate of w: no point with s > 0"""
    need(set(L) == {"p", "e"} and ints(L["e"]) and type(L["e"]) is list, "bad empty leaf"); r = [0] * V
    for t in L["e"]:
        need(type(t) is list and len(t) == 2 and 0 <= t[0] < len(G) and t[1] >= 0, "bad empty leaf")
        for i, x in enumerate(G[t[0]]): r[i] += t[1] * x
    need(max(r) <= 0 and max(r[:n]) < 0, "the cell is not proved to be empty")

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
    need(type(root) is list and ints(root) and len(root) >= V and all(type(g) is list and len(g) == V for g in root), "bad root")
    for i in range(V): need(root[i] == [int(i == j) for j in range(V)], "bad coordinate form")
    cut = [0] * 8 + [2 * ((i - 8) % 2) - 1 for i in range(8, n)]  # inner mass of part 1 minus inner mass of part 0 (it is 0)
    sym = []
    for g in root[V:]:
        if primitive(g) in MEAN: continue
        need(not any(g[n:]), "unknown root form"); g = g[:n]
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
            h = r["h"]; need(type(h) is list and len(h) == V and all(type(x) is int for x in h), "bad split")
            stack.append((p + "0", G + [h])); stack.append((p + "1", G + [[-x for x in h]]))
        elif "e" in r: check_empty(G, r); leaves += 1
        else: check_leaf(G, r, K); leaves += 1
    need(seen == len(node), "unreachable cells"); return start, leaves
def read_top(d):
    recs = load(os.path.join(d, "top.jsonl.xz")); need(recs and type(recs[0]) is dict and set(recs[0]) == {"root"}, "bad header"); check_root(recs[0]["root"]); top = {}
    for r in recs[1:]:
        need(type(r) is dict and set(r) == {"p", "h"} and type(r["p"]) is str and set(r["p"]) <= {"0", "1"} and r["p"] not in top and type(r["h"]) is list and len(r["h"]) == V and all(type(x) is int for x in r["h"]), "bad top split"); top[r["p"]] = r["h"]
    return recs[0]["root"], top
def job(a):
    fn, root, top = a
    try:
        p, leaves = check_part(load(fn), root, top); need(os.path.basename(fn) == "part-%s.jsonl.xz" % p, "the file name does not agree with the path inside"); return fn, True, p, leaves
    except Reject as e: return fn, False, str(e), 0
    except Exception as e: return fn, False, "malformed (%s: %s)" % (type(e).__name__, e), 0
def uncovered(starts, top):
    """compares the parts with the open ends of the tree formed by the top splits: returns the list of differences, [] if they agree"""
    S = set(starts); used = set(); bad = []
    def go(p):
        if p in S: S.discard(p)
        elif p in top: used.add(p); go(p + "0"); go(p + "1")
        else: bad.append("missing " + p)
    go(""); bad += ["extra " + p for p in sorted(S)] + ["unused split " + p for p in sorted(set(top) - used)]
    return bad + (["repeated part"] if len(starts) != len(set(starts)) else [])
def verify_dir(d, jobs=None):
    try: root, top = read_top(d)
    except Reject as e: print("REJECT top:", e); return False
    except Exception as e: print("REJECT top: cannot be read (%s: %s)" % (type(e).__name__, e)); return False
    files = sorted(os.path.join(d, f) for f in os.listdir(d) if f.startswith("part-") and f.endswith(".jsonl.xz")); ok = bool(files); starts = []; total = 0
    with ProcessPoolExecutor(jobs) as P:
        for fut in as_completed([P.submit(job, (f, root, top)) for f in files]):
            try: fn, good, info, leaves = fut.result()
            except Exception as e: ok = False; print("REJECT: a worker process died (%s)" % type(e).__name__); break
            if good: starts.append(info); total += leaves
            else: ok = False; print("REJECT %s: %s" % (os.path.basename(fn), info), flush=True)
    bad = uncovered(starts, top)
    if bad: ok = False; print("REJECT: the parts do not cover the root cell (%d differences: %s)" % (len(bad), ", ".join(bad[:12])))
    print("%s: %d parts, %d leaves, %d root forms" % ("ACCEPT" if ok else "REJECT", len(files), total, len(root))); return ok

def selftest(d):
    """genuine parts are accepted, altered copies are rejected"""
    root, top = read_top(d); files = sorted(glob.glob(os.path.join(d, "part-*.jsonl.xz")), key=os.path.getsize); allok = True
    def smallest(kinds):                                          # smallest part that contains all these kinds of data
        for f in files:
            L = load(f)
            if len(L) >= 5 and all(any(k in r for r in L) for k in kinds): return L
    sample = smallest("sohcqd"); check_part(sample, root, top); print("  genuine part accepted")
    def leafs(L): return [r for r in L if "D" in r]
    def one(L, k): return next(r for r in leafs(L) if k in r)
    def t_constant(L, R): return 51
    def t_missing(L, R): L.remove(leafs(L)[0])
    def t_weight(L, R): leafs(L)[0]["D"] *= 2
    def t_product(L, R): r = one(L, "c"); r["c"][0][2] += r["D"]
    def t_negative(L, R): r = one(L, "h"); r["h"][0][1] = -r["h"][0][1]
    def t_half(L, R): r = next(r for r in leafs(L) if any(x[0] >= 0 for x in r.get("s", []))); x = next(x for x in r["s"] if x[0] >= 0); x[3] = [1]
    def t_arc(L, R): r = one(L, "o"); r["o"][0][3] = [1]
    def t_derived(L, R): r = one(L, "d"); r["d"][0][1] = [1]
    def t_repeated(L, R): r = one(L, "o"); r["o"][0][1].append(r["o"][0][1][0])
    def t_inside(L, R): x = one(L, "o")["o"][0]; x[0] |= 1 << x[1][0]                       # a block of the arc also in the free set
    def t_twice(L, R): x = next(x for r in leafs(L) for x in r.get("s", []) if x[0] >= 0); x[0] |= 1 << x[1]     # the partial block also complete
    def t_notfree(L, R): x = one(L, "o")["o"][0]; x[0] |= next(1 << i for i in range(n) if i not in x[1] and any(touch(i, j) for j in x[1]))
    def t_relation(L, R): r = one(L, "h"); r["h"][0][0] = (r["h"][0][0] + 1) % 20
    def t_split(L, R): r = next(r for r in L if "h" in r and type(r["h"][0]) is int); r["h"] = [-x for x in r["h"]]
    def t_square(L, R): r = one(L, "q"); r["q"][0][1] = [r["q"][0][1]]
    def t_float(L, R): leafs(L)[0]["D"] = float(leafs(L)[0]["D"])
    def t_extra(L, R): leafs(L)[0]["note"] = 1
    def t_root(L, R): g = next(g for g in R if -3 in g and not any(g[n:])); g[g.index(2)] = -3
    def t_mean(L, R): g = next(g for g in R[V:] if any(g[n:]) and 2 in g); g[g.index(2)] = 3
    def t_symmetry(L, R): g = [0] * V; g[8] = 1; g[6] = -1; R.append(g)
    for name, t in [(k, v) for k, v in locals().items() if k.startswith("t_")]:
        L = copy.deepcopy(sample); R = copy.deepcopy(root); K = t(L, R) or 50
        try: check_root(R); check_part(L, R, top, K); print("  %-12s NOT rejected" % name[2:]); allok = False
        except Reject as e: print("  %-12s rejected (%s)" % (name[2:], e))
    starts = [min((r["p"] for r in load(f)), key=len) for f in files]
    good = not uncovered(starts, top); bad = not uncovered(starts[1:], top) or not uncovered(starts + starts[:1], top); print("  all parts cover the root cell, and not if one is removed or repeated:", good and not bad); return allok and good and not bad

if __name__ == "__main__":
    if sys.argv[1:2] == ["--selftest"]: sys.exit(0 if selftest(sys.argv[2]) else 1)
    args = sys.argv[1:]; jobs = None
    if "--jobs" in args: i = args.index("--jobs"); jobs = int(args[i + 1]); del args[i:i + 2]
    if len(args) != 1: sys.exit(__doc__)
    sys.exit(0 if verify_dir(args[0], jobs) else 1)
