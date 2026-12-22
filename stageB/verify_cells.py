#!/usr/bin/env python3
"""verify_cells.py -- independent exact verifier for the cell certificates.

Shares no code with the search (cellsearch.cpp) or the exactifier (exactify.py);
only the Python standard library and exact integers are used.

Claim checked for a certificate of a core F (triangle-free, vertices 0..k-1):
  for every real w >= 0 on V(F) with total s = sum w and  w(I) <= (2/5) s  for every
  independent set I of F, there is f with 0 <= f <= w, sum f = s/2 and
     sum_{uv in E(F)} f_u f_v  <=  s^2 / 50.

Certificate = compressed (.gz or .xz) JSON lines (see CERTIFICATE_FORMAT.md).
usage: verify_cells.py cert.jsonl.gz [...]      verify certificates
       verify_cells.py --selftest cert.jsonl.gz  tampered copies must be rejected
"""
import sys, os, gzip, lzma, json, copy, itertools
from multiprocessing import Pool

class Reject(Exception): pass
def need(cond, msg):
    if not cond: raise Reject(msg)
def isint(*xs): return all(type(x) is int for x in xs)

def check_types(lines):
    """Only exact integers may enter the arithmetic: floats (1.0 == 1 in Python), booleans, null, NaN and Infinity
    are refused everywhere, and every record must have exactly the expected shape."""
    def ints(x): return type(x) is int or (type(x) is list and all(ints(y) for y in x))
    need(type(lines) is list and len(lines) >= 2 and all(type(r) is dict for r in lines), "bad file structure")
    need(set(lines[0]) == {"core", "root"} and type(lines[0]["core"]) is str, "bad header")
    need(type(lines[0]["root"]) is list and all(type(g) is list and ints(g) for g in lines[0]["root"]), "non-integer data in a root form")
    for r in lines[1:]:
        need(set(r) in ({"p", "h"}, {"p", "D", "s", "c", "q"}) and type(r["p"]) is str, "bad record")
        need(all(ints(v) for x, v in r.items() if x != "p"), "non-integer data in a record")
        need(all(type(v) is list for x, v in r.items() if x not in ("p", "D")), "bad record")

def graph6(s):
    need(len(s) > 0 and all(63 <= ord(c) <= 126 for c in s), "bad graph6 string")
    n = ord(s[0]) - 63
    need(1 <= n <= 30, "bad order")
    stream = "".join(format(ord(c) - 63, "06b") for c in s[1:])
    pairs = [(i, j) for j in range(n) for i in range(j)]
    need(len(stream) >= len(pairs) and len(stream) - len(pairs) < 6, "bad graph6 length")
    need("1" not in stream[len(pairs):], "bad graph6 padding")
    edges = {frozenset(p) for p, b in zip(pairs, stream) if b == "1"}
    return n, edges

def automorphisms(n, E):
    deg = [sum(1 for e in E if v in e) for v in range(n)]
    res = []
    def extend(img):
        v = len(img)
        if v == n: res.append(tuple(img)); return
        for c in range(n):
            if c not in img and deg[c] == deg[v] and all((frozenset((u, v)) in E) == (frozenset((img[u], c)) in E) for u in range(v)):
                extend(img + [c])
    extend([])
    return res

def check_root(n, E, root):
    """Every root form must hold for all admissible w, after replacing w by w o pi for some automorphism pi."""
    need(len(root) >= n and all(isint(*g) for g in root), "bad root forms")
    for v in range(n):
        need(root[v] == [int(u == v) for u in range(n)], "form %d is not a coordinate" % v)
    sym = []
    for g in root[n:]:
        need(len(g) == n and isint(*g), "bad root form")
        if set(g) <= {2, -3}:                       # 2 s - 5 w(I) >= 0, I independent
            I = [v for v in range(n) if g[v] == -3]
            need(all(frozenset(p) not in E for p in itertools.combinations(I, 2)), "root set not independent")
        else:                                       # w_a - w_b >= 0
            need(sorted(g) == [-1] + [0] * (n - 2) + [1], "unknown root form")
            sym.append((g.index(1), g.index(-1)))
    if sym:
        group = automorphisms(n, E)
        reps = []
        for a, b in sym:
            if a not in reps: reps.append(a)
        need([a for a, _ in sym] == sorted((a for a, _ in sym), key=reps.index), "symmetry forms not grouped")
        for a in reps:                              # chain of pointwise stabilisers
            orbit = {p[a] for p in group}
            need(all(b in orbit for x, b in sym if x == a), "symmetry form not justified")
            group = [p for p in group if p[a] == a]

def check_leaf(n, E, G, L, K=50):
    nb = [[u for u in range(n) if frozenset((u, v)) in E] for v in range(n)]
    D = L["D"]; need(isint(D) and D > 0, "bad D")
    # M accumulates (matrix of) D * ( sum L_j Q_j + sum c g g + sum d l^2 ), times 4
    M = [[0] * n for _ in range(n)]
    tot = 0
    def combo(terms, target):
        """target = nonneg combination of cell forms + nonneg coefficients"""
        d = terms[0]; need(isint(d) and d > 0, "bad denominator")
        r = [d * t for t in target]
        for a, m in terms[1:]:
            need(isint(a, m) and m >= 0 and 0 <= a < len(G), "bad multiplier")
            for i in range(n): r[i] -= m * G[a][i]
        need(all(x >= 0 for x in r), "validity of a half not proved")
    for item in L["s"]:
        need(len(item) == (3 if item[0] == -1 else 5), "bad strategy")
        T, p, m = item[:3]
        need(isint(T, p, m) and m >= 0, "bad strategy")
        tot += m                                     # weight of the strategy is 4 m / D
        need(T >= -1, "bad strategy")
        if T == -1:                                  # f = w/2
            F = [[int(i == j) for j in range(n)] for i in range(n)]
        else:                                        # f = w on T, s/2 - w(T) on p
            need(0 <= T < 1 << n and 0 <= p < n and not T >> p & 1, "bad (T,p)")
            t = [T >> i & 1 for i in range(n)]
            combo(item[3], [1 - 2 * x for x in t])                                  # s - 2w(T) >= 0
            combo(item[4], [2 * (x or i == p) - 1 for i, x in enumerate(t)])        # 2w(T+p) - s >= 0
            F = [[2 * t[i] * int(i == j) for j in range(n)] for i in range(n)]
            F[p] = [1 - 2 * x for x in t]
        # rows of F give 2 f_v as linear forms; 4 Q(w) = sum_{uv in E} (2f_u)(2f_v)
        for u in range(n):
            if any(F[u]):
                for v in nb[u]:
                    if u < v and any(F[v]):
                        for i, x in enumerate(F[u]):
                            if x:
                                Mi = M[i]
                                for j, y in enumerate(F[v]):
                                    if y: Mi[j] += 4 * m * x * y
    need(4 * tot == D, "strategy weights do not sum to 1")
    for a, b, c in L["c"]:
        need(isint(a, b, c) and c >= 0 and 0 <= a < len(G) and 0 <= b < len(G), "bad product term")
        gb = G[b]
        for i, x in enumerate(G[a]):
            if x:
                Mi = M[i]; z = 4 * c * x
                for j in range(n): Mi[j] += z * gb[j]
    for q in L["q"]:
        need(len(q) == n + 1 and isint(*q) and q[0] >= 0, "bad square")
        l = q[1:]
        for i, x in enumerate(l):
            if x:
                Mi = M[i]; z = 4 * q[0] * x
                for j in range(n): Mi[j] += z * l[j]
    # D s^2 / K - (accumulated)/4 must have nonnegative coefficients
    for i in range(n):
        need(4 * D >= K * M[i][i], "negative coefficient")
        for j in range(i): need(8 * D >= K * (M[i][j] + M[j][i]), "negative coefficient")

def verify(lines, K=50):
    check_types(lines)
    head = lines[0]; n, E = graph6(head["core"])
    need(not any(all(frozenset(p) in E for p in itertools.combinations(t, 2)) for t in itertools.combinations(range(n), 3)), "core has a triangle")
    root = head["root"]; check_root(n, E, root)
    node = {}
    for r in lines[1:]:
        need(r["p"] not in node and set(r["p"]) <= {"0", "1"}, "duplicate or bad path"); node[r["p"]] = r
    leaves = 0; visited = 0
    stack = [("", root)]
    while stack:                                    # walk the tree: the cells cover the root cone
        p, G = stack.pop(); need(p in node, "missing cell " + p); r = node[p]; visited += 1
        if "h" in r:
            h = r["h"]; need(len(h) == n and isint(*h), "bad split")
            stack.append((p + "0", G + [h])); stack.append((p + "1", G + [[-x for x in h]]))
        else:
            check_leaf(n, E, G, r, K); leaves += 1
    need(visited == len(node), "unreachable cells")
    return head["core"], n, leaves

def no_floats(x): raise Reject("floating-point number in the file: " + x[:20])
def no_duplicates(pairs):
    need(len({k for k, v in pairs}) == len(pairs), "duplicate key in a record"); return dict(pairs)
def load(fn):
    with (lzma.open if fn.endswith(".xz") else gzip.open)(fn, "rt") as f:
        return [json.loads(l, parse_float=no_floats, parse_constant=no_floats, object_pairs_hook=no_duplicates) for l in f]
def job(fn):
    try: c, n, l = verify(load(fn)); return (True, f"ACCEPT {c} k={n} leaves={l}")
    except Reject as e: return (False, f"REJECT {fn}: {e}")
    except Exception as e: return (False, f"REJECT {fn}: malformed ({type(e).__name__}: {e})")

def selftest(fn):
    good = load(fn); print(job(fn)[1])
    def leafs(L): return [r for r in L if "D" in r]
    def t_const(L): return 51                                  # 1/51 is false: must be rejected
    def t_missing(L): L.remove(leafs(L)[0])
    def t_weight(L): r = leafs(L)[0]; r["D"] *= 2
    def t_prod(L): r = next(r for r in leafs(L) if r["c"]); r["c"][0][2] += r["D"]
    def t_neg(L): r = next(r for r in leafs(L) if r["c"]); r["c"][0][2] = -r["c"][0][2]
    def t_valid(L):
        r = next(r for r in leafs(L) if any(len(s) > 3 for s in r["s"])); s = next(s for s in r["s"] if len(s) > 3); s[3] = [1]; s[4] = [1]
    def t_indep(L):
        g = next(g for g in L[0]["root"] if -3 in g); g[next(i for i, x in enumerate(g) if x == 2)] = -3
    def t_sym(L):
        n = len(L[0]["root"][0]); used = [g for g in L[0]["root"] if sorted(g)[0] == -1]
        L[0]["root"].append([1 if i == (0) else -1 if i == 1 else 0 for i in range(n)] if not used else [-x for x in used[0]])
    def t_float(L): L[0]["root"][0] = [float(x) for x in L[0]["root"][0]]     # 1.0 == 1, but not exact arithmetic
    def t_bool(L): L[0]["root"][0] = [x == 1 for x in L[0]["root"][0]]
    def t_extra(L): leafs(L)[0]["s"][0].append([7, 7])            # an ignored extra field is refused too
    allok = True
    for name, t in list(locals().items()):
        if name.startswith("t_"):
            L = copy.deepcopy(good); K = t(L) or 50
            try: verify(L, K); print("  %-10s NOT rejected" % name); allok = False
            except Reject as e: print("  %-10s rejected (%s)" % (name, e))
            except Exception as e: print("  %-10s crashed instead of a clean rejection: %r" % (name, e)); allok = False
    # a forged file made by the adversarial review; an earlier version of this program accepted it (floats in the root forms)
    fake = os.path.join(os.path.dirname(os.path.abspath(__file__)), "forged", "forged_c5_floats.jsonl.xz")
    good_, msg = job(fake); print("  forged C5 file:", msg.replace(fake, "").strip()); allok &= not good_ and "floating-point" in msg   # a missing or unreadable file does not count
    return allok

if __name__ == "__main__":
    if sys.argv[1] == "--selftest": sys.exit(0 if selftest(sys.argv[2]) else 1)
    ok = True
    with Pool() as P:
        for good, msg in P.imap_unordered(job, sys.argv[1:]): print(msg, flush=True); ok &= good
    print("ALL ACCEPTED" if ok else "SOME REJECTED"); sys.exit(0 if ok else 1)
