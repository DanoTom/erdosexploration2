#!/usr/bin/env python3
"""Second, independent verifier for Proposition 17 of PROOF.md (conditions W1, W2, W3).

Written from PROOF.md and FORMAT.md only, before reading verify_vega.py.
Standard library only, exact integers only.

USAGE
  python3 -I second_verifier_vega.py CERTIFICATE_FOLDER            full check, one core
  python3 -I second_verifier_vega.py CERTIFICATE_FOLDER --shard i/n
        checks root forms, tree coverage and only every n-th part file (0 <= i < n).
        Run all n shards to check everything. A shard never prints ACCEPT.
  python3 -I second_verifier_vega.py --selftest [seed] [rounds]
        compares every formula used here with brute force on random weighted words.

OUTPUT  one line per part file, then ACCEPT (exit code 0) or REJECT (exit code 1).
ACCEPT is printed only when the whole tree is covered and every leaf was checked.

METHOD  A quadratic form R in 26 variables has only nonnegative coefficients iff
  R(e_i) >= 0 for all i   and   R(e_i+e_j) - R(e_i) - R(e_j) >= 0 for all i < j.
So no polynomial is ever expanded: every candidate, relation, product and square is a
number, computed by its definition in PROOF.md at each of the 26+325 = 351 points.
The joined/partial/unrelated table is read off an explicit graph F(W) built from
(E1)-(E3), not typed in.

TWO POINTS THAT FORMAT.md LEAVES OPEN
  Empty leaves (W3): not described there. Read here as {"p": path, "e": [[a, m], ...]}; this was
    a guess, confirmed afterwards by reading check_empty in verify_vega.py.
  Order of the equalities i = 2..13 of (Q2): taken as i = 2 + 2(3j+k) + (0 for +, 1 for -). Every
    order is sound (both signs are valid relations), a wrong one could only cause a REJECT.
STRICTER than verify_vega.py: file names must match the paths inside, other files in the folder
  are refused, every coefficient must be an integer.  LOOSER: any positive multiple of a root form
  of (W1) is accepted, as (W1) says.
The full run took 30 s on one core for 6518 leaves.
"""
import itertools
import json
import lzma
import os
import random
import re
import sys
from fractions import Fraction

NB, NV = 14, 26
# A record {"p": path, EMPTY_KEY: [[a, m], ...]}
# is read as: sum of m*(form a) has no positive coefficient and is < 0 at the 14 weights.
EMPTY_KEY = "e"


class Reject(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Reject(msg)


# ---------------------------------------------------------------- the graph and the blocks
OUTER = [("A", 0), ("A", 1), ("A", 2), ("U", 0), ("U", 1), ("U", 2), ("x",), ("y",)]
INNER = [(k, j) for k in range(3) for j in range(2)]          # position 8 + 2k + j


def outer_adjacent(p, q):
    """(E3)"""
    for a, b in ((p, q), (q, p)):
        if a[0] == "A" and b[0] == "U" and a[1] != b[1]:
            return True
        if a[0] == "x" and b[0] in ("A", "y"):
            return True
        if a[0] == "y" and b[0] == "U":
            return True
    return False


def vertices_adjacent(p, q):
    """Vertices are ('in', position, type) or an element of OUTER."""
    if p[0] == "in" and q[0] == "in":                          # (E1)
        if p[1] > q[1]:
            p, q = q, p
        return p[1] < q[1] and q[2] == (p[2] + 1) % 3
    if p[0] == "in":
        p, q = q, p
    if q[0] == "in":                                           # (E2)
        return p[0] in ("A", "U") and p[1] == q[2]
    return outer_adjacent(p, q)


def ib(k, j):
    return 8 + 2 * (k % 3) + j


def zvar(P, Q):
    """Index of the variable z_{P->Q}; P, Q are block positions of a partial pair."""
    (k, j), (l, i) = INNER[P - 8], INNER[Q - 8]
    assert i == j
    if l == (k + 1) % 3:
        return 14 + 2 * (3 * j + k)
    return 14 + 2 * (3 * j + l) + 1


def block_table():
    """0 unrelated, 1 joined, 2 partial, read off F(W) for a word with rich parts."""
    part = [0, 1, 2] * 3
    word = part + part
    members = [[v] for v in OUTER] + [[] for _ in INNER]
    for pos, t in enumerate(word):
        members[ib(t, 0 if pos < len(part) else 1)].append(("in", pos, t))
    rel = [[0] * NB for _ in range(NB)]
    for b in range(NB):
        for d in range(NB):
            hits = {vertices_adjacent(p, q) for p in members[b] for q in members[d] if p != q}
            rel[b][d] = 2 if len(hits) == 2 else (1 if hits == {True} else 0)
    return rel


REL = block_table()
TOUCH = [[r != 0 for r in row] for row in REL]
PARTIAL = [(b, d) for b in range(NB) for d in range(NB) if REL[b][d] == 2]   # ordered pairs
JOINED = [(b, d) for b in range(NB) for d in range(b) if REL[b][d] == 1]
# the partial pairs once each, first the block (k,j), then (k+1,j)
PARTIAL_FWD = [(ib(k, j), ib(k + 1, j)) for j in range(2) for k in range(3)]
assert len(PARTIAL) == 12 and len(JOINED) == 28
assert {frozenset(p) for p in PARTIAL} == {frozenset(p) for p in PARTIAL_FWD}


# ---------------------------------------------------------------- root forms (Lemma 11)
def total(c):
    return [c] * NB + [0] * (NV - NB)


def zsets(k):
    k %= 3
    return ((k, 3 + k), (k, 7), (3 + k, 6))


def primitive(f):
    from math import gcd
    g = 0
    for c in f:
        g = gcd(g, c)
    return tuple(c // g for c in f) if g else tuple(f)


def lemma11_forms():
    """dict: primitive form -> name"""
    out = {}

    def put(f, name):
        out.setdefault(primitive(f), name)

    for P, Q in PARTIAL:                                                     # (L1)
        f = [0] * NV
        f[Q] += 1
        f[zvar(P, Q)] -= 1
        put(f, "L1")
    for mask in range(1 << NB):                                              # (L2)
        I = [b for b in range(NB) if mask >> b & 1]
        if any(TOUCH[b][d] for b in I for d in I):
            continue
        f = total(2)
        for b in I:
            f[b] -= 5
        put(f, "L2")
    for sign in (1, -1):                                                     # (L3)
        f = [0] * NV
        for k in range(3):
            f[ib(k, 1)] += sign
            f[ib(k, 0)] -= sign
        put(f, "L3")
    for k in range(3):
        for j in range(2):
            P = ib(k, j)
            for Z in zsets(k):                                               # (L4)
                f = total(2)
                for Q in range(8, NB):
                    if REL[P][Q] == 1:
                        f[Q] -= 5
                    elif REL[P][Q] == 2:
                        f[zvar(P, Q)] -= 5
                for b in Z:
                    f[b] -= 5
                put(f, "L4")
            for Z in zsets(k + 2):                                           # (L5)
                f = total(4)
                f[P] -= 5
                for i in range(2):
                    if i > j:
                        f[ib(k, i)] -= 10
                    if i <= j:
                        f[ib(k + 1, i)] -= 10
                f[zvar(P, ib(k + 1, j))] += 10
                for b in Z:
                    f[b] -= 10
                put(f, "L5")
            for Z in zsets(k + 1):                                           # (L6)
                f = total(4)
                f[P] -= 5
                for i in range(2):
                    if i < j:
                        f[ib(k, i)] -= 10
                    if i >= j:
                        f[ib(k - 1, i)] -= 10
                f[zvar(P, ib(k - 1, j))] += 10
                for b in Z:
                    f[b] -= 10
                put(f, "L6")
    return out


# ---------------------------------------------------------------- the group (Lemma 15)
def group():
    G = set()
    for perm in itertools.permutations(range(3)):
        even = perm in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
        for eps in (0, 1):
            g = []
            for v in OUTER:
                if v[0] in "AU":
                    letter = v[0] if eps == 0 else ("U" if v[0] == "A" else "A")
                    g.append(OUTER.index((letter, perm[v[1]])))
                else:
                    letter = v[0] if eps == 0 else ("y" if v[0] == "x" else "x")
                    g.append(OUTER.index((letter,)))
            for k, j in INNER:
                g.append(ib(perm[k], j if even else 1 - j))
            G.add(tuple(g))
    # sanity: a group of 12 permutations that keeps the block table
    assert len(G) == 12
    for g in G:
        assert sorted(g) == list(range(NB))
        assert all(REL[g[b]][g[d]] == REL[b][d] for b in range(NB) for d in range(NB))
        for h in G:
            assert tuple(g[h[b]] for b in range(NB)) in G
    return sorted(G)


def check_root(root):
    need(type(root) is list and len(root) >= NV, "root: not a list of >= 26 forms")
    for f in root:
        check_form(f)
    for i in range(NV):
        need(root[i] == [int(i == t) for t in range(NV)], "root form %d is not a unit vector" % i)
    allowed, G, order, count = lemma11_forms(), group(), [], {}
    for n, f in enumerate(root[NV:], NV):
        prim = primitive(f)
        kind = allowed.get(prim)
        if kind is None:
            pos = [i for i in range(NV) if prim[i] == 1]
            neg = [i for i in range(NV) if prim[i] == -1]
            need(len(pos) == 1 and len(neg) == 1 and sum(map(abs, prim)) == 2
                 and pos[0] < NB and neg[0] < NB, "root form %d is not justified" % n)
            A, B = pos[0], neg[0]
            if A not in order:
                order.append(A)
            before = order[:order.index(A)]
            need(any(g[A] == B and all(g[c] == c for c in before) for g in G),
                 "root form %d: no symmetry" % n)
            kind = "symmetry"
        count[kind] = count.get(kind, 0) + 1
    return count


# ---------------------------------------------------------------- types
def is_int(x):
    return type(x) is int                                       # excludes booleans and floats


def check_form(f):
    need(type(f) is list and len(f) == NV and all(is_int(c) for c in f), "malformed form")


def no_duplicate_keys(pairs):
    d = dict(pairs)
    need(len(d) == len(pairs), "duplicate key in a record")
    return d


def bad_constant(s):
    raise Reject("constant %s in JSON" % s)


# ---------------------------------------------------------------- candidates as numbers
def cost200_all(w):
    """200 * C(*) at the vector w (Lemma 13(a))."""
    return 50 * (sum(w[b] * w[d] for b, d in JOINED)
                 + sum(w[b] * w[zvar(b, d)] for b, d in PARTIAL_FWD))


def cost200_TP(T, P, w):
    """200 * C(T,P) at the vector w (Lemma 13(b)); T is a list of blocks."""
    s = sum(w[:NB])
    two_r = s - 2 * sum(w[b] for b in T)
    inside = 0
    for b, d in JOINED:
        if b in T and d in T:
            inside += w[b] * w[d]
    for b, d in PARTIAL_FWD:
        if b in T and d in T:
            inside += w[b] * w[zvar(b, d)]
    to_P = 0
    for b in T:
        if REL[P][b] == 1:
            to_P += w[b]
        elif REL[P][b] == 2:
            to_P += w[zvar(P, b)]
    return 200 * inside + 100 * two_r * to_P


def arc_twoJ(seq, w):
    """2 * J of Lemma 14 at the vector w."""
    twoJ, q = 0, len(seq)
    for a in range(q):
        B = seq[a]
        twoJ += w[B] * w[B]
        passed = []
        for step in range(1, q):
            D = seq[(a + step) % q]
            if any(TOUCH[D][c] for c in passed) or REL[B][D] == 1:
                break
            if REL[B][D] == 2:
                if (B, D) in PARTIAL_FWD:                       # B = (k,j), D = (k+1,j)
                    twoJ += 2 * w[B] * (w[D] - w[zvar(B, D)])
                break
            twoJ += 2 * w[B] * w[D]
            passed.append(D)
    return twoJ


def cost200_arc(O, seq, w):
    """200 * C(O; B_1..B_q) = 4 s^2 + 12 m s - 40 m w(O) - 40 J at the vector w."""
    s = sum(w[:NB])
    m = sum(w[b] for b in seq)
    return 4 * s * s + 12 * m * s - 40 * m * sum(w[b] for b in O) - 20 * arc_twoJ(seq, w)


def relation(i, w):
    """Left side of relation number i of FORMAT.md at the vector w."""
    if i < 2:                                                   # (Q1)
        part = [ib(k, i) for k in range(3)]
        return (sum(w[b] for b in part) ** 2
                - 4 * sum(w[ib(k, i)] * w[zvar(ib(k, i), ib(k + 1, i))] for k in range(3)))
    if i < 14:                                                  # (Q2), both signs
        # FORMAT.md does not give the order; any order is sound, a wrong one can only reject.
        P, Q = PARTIAL_FWD[(i - 2) // 2]
        v = w[P] * w[zvar(P, Q)] - w[Q] * w[zvar(Q, P)]
        return v if (i - 2) % 2 == 0 else -v
    j, k = divmod(i - 14, 3)                                    # (Q3)
    A, B, D = ib(k, j), ib(k + 1, j), ib(k + 2, j)
    return (2 * w[A] * w[B] - w[A] * w[zvar(A, B)] - w[A] * w[zvar(D, B)] - w[B] * w[zvar(D, A)])


# ---------------------------------------------------------------- the 351 points
PAIRS = [(i, j) for i in range(NV) for j in range(i + 1, NV)]
POINTS = [[int(t == i) for t in range(NV)] for i in range(NV)]
POINTS += [[int(t in p) for t in range(NV)] for p in PAIRS]


def at_points(form):
    return form + [form[i] + form[j] for i, j in PAIRS]


def coefficients_nonnegative(R):
    if min(R[:NV]) < 0:
        return False
    return all(R[NV + n] >= R[i] + R[j] for n, (i, j) in enumerate(PAIRS))


CACHE = {}


def values(key, fn):
    if key not in CACHE:
        CACHE[key] = [fn(w) for w in POINTS]
    return CACHE[key]


S_SQUARED = [sum(w[:NB]) ** 2 for w in POINTS]


# ---------------------------------------------------------------- leaves
def check_proof(l, proof, forms):
    need(type(proof) is list and len(proof) >= 1 and is_int(proof[0]) and proof[0] > 0,
         "malformed proof")
    rest = [proof[0] * c for c in l]
    for item in proof[1:]:
        need(type(item) is list and len(item) == 2 and is_int(item[0]) and is_int(item[1])
             and 0 <= item[0] < len(forms) and item[1] >= 0, "malformed proof item")
        g, m = forms[item[0]], item[1]
        rest = [r - m * c for r, c in zip(rest, g)]
    need(min(rest) >= 0, "a proof does not show that its form is nonnegative")


def block_form(blocks, inside, outside):
    return [inside if b in blocks else outside for b in range(NB)] + [0] * (NV - NB)


def check_leaf(r, forms, vals):
    if EMPTY_KEY in r:                                          # (W3)
        need(set(r) == {"p", EMPTY_KEY}, "unknown keys in an empty leaf")
        acc = [0] * NV
        need(type(r[EMPTY_KEY]) is list, "malformed empty leaf")
        for it in r[EMPTY_KEY]:
            need(type(it) is list and len(it) == 2 and is_int(it[0]) and is_int(it[1])
                 and 0 <= it[0] < len(forms) and it[1] >= 0, "malformed empty leaf item")
            acc = [x + it[1] * c for x, c in zip(acc, forms[it[0]])]
        need(max(acc) <= 0 and max(acc[:NB]) < 0, "the leaf is not empty")
        return
    need({"p", "D"} <= set(r) <= {"p", "D", "s", "o", "h", "c", "d", "q"}, "unknown keys in a leaf")
    D = r["D"]
    need(is_int(D) and D > 0, "D is not a positive integer")
    for key in "sohcdq":
        need(type(r.get(key, [])) is list and all(type(t) is list for t in r.get(key, [])),
             "list %s is malformed" % key)
    R = [D * v for v in S_SQUARED]
    N = 0

    def subtract(n, V):
        need(is_int(n) and n >= 0, "a multiplier is not a nonnegative integer")
        R[:] = [x - n * v for x, v in zip(R, V)]

    for t in r.get("s", []):
        need(len(t) in (3, 5) and is_int(t[0]) and is_int(t[1]) and is_int(t[2]), "malformed s item")
        T, P, n = t[:3]
        if len(t) == 3:
            need(T == -1 and P == -1, "s item without proofs")
            V = values("*", cost200_all)
        else:
            need(0 <= T < 1 << NB and 0 <= P < NB and not T >> P & 1, "bad pair (T,P)")
            TT = [b for b in range(NB) if T >> b & 1]
            check_proof(block_form(TT, -1, 1), t[3], forms)               # s - 2w(T)
            check_proof(block_form(TT + [P], 1, -1), t[4], forms)         # 2w(T+P) - s
            V = values((T, P), lambda w: cost200_TP(TT, P, w))
        subtract(n, V)
        N += n
    for t in r.get("o", []):
        need(len(t) == 4 and is_int(t[0]) and type(t[1]) is list and is_int(t[2]), "malformed o item")
        O, seq, n, proof = t
        need(0 <= O < 1 << NB and len(seq) >= 1 and all(is_int(b) and 0 <= b < NB for b in seq)
             and len(set(seq)) == len(seq), "bad sequence")
        OO = [b for b in range(NB) if O >> b & 1]
        need(not set(OO) & set(seq), "a block is in O and in the sequence")
        need(not any(TOUCH[b][d] for b in OO for d in OO + seq), "O touches O or the sequence")
        check_proof(block_form(OO + seq, 1, -1), proof, forms)            # 2w(O) + 2m - s
        subtract(n, values((O, tuple(seq)), lambda w: cost200_arc(OO, seq, w)))
        N += n
    need(N > 0 and 4 * N == D, "the weights of the candidates do not sum to 1")
    # relations, products and squares, collected in X and subtracted with the factor 50
    X = [0] * len(POINTS)
    for t in r.get("h", []):
        need(len(t) == 2 and is_int(t[0]) and 0 <= t[0] < 20 and is_int(t[1]) and t[1] >= 0,
             "malformed h item")
        i, n = t
        X = [x + n * v for x, v in zip(X, values(("h", i), lambda w: relation(i, w)))]
    for t in r.get("c", []):
        need(len(t) == 3 and all(is_int(x) for x in t) and t[2] >= 0
             and 0 <= t[0] < len(forms) and 0 <= t[1] < len(forms), "malformed c item")
        n = t[2]
        X = [x + n * (u * v) for x, u, v in zip(X, vals[t[0]], vals[t[1]])]
    for t in r.get("d", []):
        need(len(t) == 4 and is_int(t[2]) and 0 <= t[2] < len(forms) and is_int(t[3]) and t[3] >= 0,
             "malformed d item")
        check_form(t[0])
        check_proof(t[0], t[1], forms)
        n = t[3]
        X = [x + n * (u * v) for x, u, v in zip(X, at_points(t[0]), vals[t[2]])]
    for t in r.get("q", []):
        need(len(t) == 1 + NV and all(is_int(x) for x in t) and t[0] >= 0, "malformed q item")
        n = t[0]
        X = [x + n * (u * u) for x, u in zip(X, at_points(t[1:]))]
    subtract(50, X)
    need(coefficients_nonnegative(R), "R has a negative coefficient")


# ---------------------------------------------------------------- files and tree
PATH = re.compile(r"[01]*\Z")


def read(name):
    out = []
    with lzma.open(name, "rt", encoding="ascii", newline="\n") as h:
        for line in h:
            r = json.loads(line, object_pairs_hook=no_duplicate_keys, parse_constant=bad_constant)
            need(type(r) is dict, "a record is not an object")
            out.append(r)
    return out


def index(records):
    nodes = {}
    for r in records:
        p = r.get("p")
        need(type(p) is str and PATH.match(p), "bad path")
        need(p not in nodes, "path %s occurs twice" % p)
        if "h" in r and "D" not in r:
            need(set(r) == {"p", "h"}, "unknown keys in a split")
            check_form(r["h"])
        nodes[p] = r
    return nodes


def is_split(r):
    return "h" in r and "D" not in r


def forms_at(root, splits, path):
    forms = list(root)
    for n, c in enumerate(path):
        h = splits[path[:n]]["h"]
        forms.append(h if c == "0" else [-x for x in h])
    return forms


def check_part(start, nodes, forms):
    """Walks the subtree below start; returns (leaves, splits). Every record must be used."""
    vals = [at_points(f) for f in forms]
    stack, leaves, splits, base = [(start, None)], 0, 0, len(forms)
    while stack:
        p, h = stack.pop()
        depth = base + len(p) - len(start)
        if h is not None:
            del forms[depth - 1:], vals[depth - 1:]
            forms.append(h)
            vals.append(at_points(h))
        need(len(forms) == depth, "internal error")
        need(p in nodes, "node %s is missing" % (p or "(root)"))
        r = nodes[p]
        if is_split(r):
            splits += 1
            stack.append((p + "1", [-x for x in r["h"]]))
            stack.append((p + "0", r["h"]))
        else:
            try:
                check_leaf(r, forms, vals)
            except Reject as e:
                raise Reject("leaf %s: %s" % (p, e))
            leaves += 1
    need(leaves + splits == len(nodes), "records that are not in the subtree")
    return leaves, splits


def verify(folder, shard=0, shards=1):
    bad = []
    names = sorted(os.listdir(folder))
    parts = {}
    for n in names:
        if n == "top.jsonl.xz":
            continue
        m = re.match(r"part-([01]*)\.jsonl\.xz\Z", n)
        need(m, "unexpected file %r" % n)
        parts[m.group(1)] = n
    top = read(os.path.join(folder, "top.jsonl.xz"))
    need(top and set(top[0]) == {"root"}, "top: first record is not the root")
    root = top[0]["root"]
    print("root forms:", len(root), check_root(root), flush=True)
    splits = index(top[1:])
    need(all(is_split(r) for r in splits.values()), "top: a record is not a split")
    # coverage: walk from the root cell; every end must be a part file, everything must be met
    missing, seen, met, todo = [], set(), set(), [""]
    while todo:
        p = todo.pop()
        if p in splits:
            need(p not in parts, "%r is a split of top and a part file" % p)
            met.add(p)
            todo += [p + "1", p + "0"]
        elif p in parts:
            seen.add(p)
        else:
            missing.append(p)
    for p in sorted(set(parts) - seen):
        bad.append("part %r is not at an end of the top tree" % p)
    need(met == set(splits), "top: splits that are not connected to the root")
    leaves = checked = 0
    for n, p in enumerate(sorted(seen)):
        if n % shards != shard:
            continue
        try:
            nodes = index(read(os.path.join(folder, parts[p])))
            l, s = check_part(p, nodes, forms_at(root, splits, p))
            leaves += l
            checked += 1
            print("ok      part %-24s %5d leaves %5d splits" % (p, l, s), flush=True)
        except (Reject, ValueError, KeyError, TypeError, OSError, EOFError, lzma.LZMAError,
                RecursionError, AttributeError) as e:
            bad.append("part %s: %s: %s" % (p, type(e).__name__, e))
            print("REJECT  part %-24s %s: %s" % (p, type(e).__name__, e), flush=True)
    print("parts present %d, checked %d, accepted leaves %d" % (len(parts), checked, leaves))
    if missing:
        frac = sum(Fraction(1, 2 ** len(p)) for p in missing)
        bad.append("the parts do not cover the root cell: %d subtrees missing: %s (tree measure %s)"
                   % (len(missing), " ".join(p or "(root)" for p in sorted(missing)), frac))
    return bad


# ---------------------------------------------------------------- self-test on random words
def max_independent(vs, mu, adj):
    if not vs:
        return 0
    v = max(vs, key=lambda a: sum(1 for b in vs if adj[a][b]))
    rest = [u for u in vs if u != v]
    if not any(adj[v][u] for u in rest):
        return sum(mu[u] for u in vs)
    return max(max_independent(rest, mu, adj),
               mu[v] + max_independent([u for u in rest if not adj[v][u]], mu, adj))


def random_word(rng):
    def part(total):
        letters = [0, 1, 2] + [rng.randrange(3) for _ in range(rng.randrange(0, 4))]
        rng.shuffle(letters)
        weights = [rng.choice((0, 0, 1, 1, 2, 3, 5, 8)) for _ in letters]
        weights = [w * rng.choice((1, 1, 0)) if rng.random() < .3 else w for w in weights]
        if sum(weights) == 0:
            weights[rng.randrange(len(weights))] = 1
        t = sum(weights)
        return letters, [Fraction(w * total, t) for w in weights]
    M = Fraction(rng.choice((0, 1, 3, 6, 10)))
    a, b = part(M), part(M)
    V = list(OUTER) + [("in", i, t) for i, t in enumerate(a[0] + b[0])]
    mu = [Fraction(rng.choice((0, 1, 1, 2, 3, 5))) for _ in OUTER] + a[1] + b[1]
    block = list(range(8)) + [ib(t, 0) for t in a[0]] + [ib(t, 1) for t in b[0]]
    return V, mu, block


def selftest(seed=1, rounds=300):
    need(__debug__, "the self-test uses assert: do not run it with -O")
    rng = random.Random(seed)
    allowed, G, arcs, tps, arcs_used = lemma11_forms(), group(), 0, 0, 0
    tight = 0
    for _ in range(rounds):
        V, mu, block = random_word(rng)
        n = len(V)
        adj = [[p != q and vertices_adjacent(V[p], V[q]) for q in range(n)] for p in range(n)]
        s = sum(mu)
        if s == 0:
            continue
        mem = [[v for v in range(n) if block[v] == b] for b in range(NB)]
        w = [sum((mu[v] for v in mem[b]), Fraction(0)) for b in range(NB)] + [None] * 12

        def mean(P, phi):
            if w[P] > 0:
                return sum(mu[p] * phi(p) for p in mem[P]) / w[P]
            return Fraction(sum(phi(p) for p in mem[P])) / len(mem[P])

        for P, Q in PARTIAL:
            w[zvar(P, Q)] = mean(P, lambda p: sum(mu[q] for q in mem[Q] if adj[p][q]))
        for p, q in itertools.combinations(range(n), 2):         # block table against the graph
            if REL[block[p]][block[q]] != 2:
                assert adj[p][q] == (REL[block[p]][block[q]] == 1)
        alpha = max_independent(list(range(n)), mu, adj)
        for f, kind in allowed.items():
            v = sum(c * x for c, x in zip(f, w))
            if kind in ("L2", "L4", "L5", "L6"):
                # f/scale = c*s - X with X <= c*(5/2)*alpha/... : replace 2s/5 by alpha
                big = max(f[:8])                                  # coefficient of s (outer not in Z)
                v += big * (Fraction(5, 2) * alpha - s)
            assert v >= 0, (kind, f)
            tight += v == 0
        for i in range(20):
            v = relation(i, w)
            assert v >= 0 and (not 2 <= i < 14 or v == 0), i

        def cost(f):
            return sum(f[p] * f[q] for p in range(n) for q in range(p) if adj[p][q])

        assert cost200_all(w) == 200 * cost([x / 2 for x in mu])
        for _ in range(12):
            order = rng.sample(range(NB), NB)
            T, acc = [], Fraction(0)
            for P in order:
                if acc + w[P] >= s / 2:
                    break
                T.append(P)
                acc += w[P]
            r = s / 2 - acc
            f = [mu[v] if block[v] in T else (mu[v] * r / w[P] if block[v] == P and w[P] else 0)
                 for v in range(n)]
            assert sum(f) == s / 2 and cost200_TP(T, P, w) == 200 * cost(f)
            tps += 1
        for _ in range(12):
            O = []
            for b in rng.sample(range(NB), rng.randrange(0, 5)):
                if not any(TOUCH[b][d] for d in O):
                    O.append(b)
            free = [b for b in range(NB) if b not in O and not any(TOUCH[b][d] for d in O)]
            if not free:
                continue
            seq = rng.sample(free, rng.randrange(1, len(free) + 1))
            S = [v for b in seq for v in mem[b] if mu[v] > 0]     # word order inside a block
            m = sum(mu[v] for v in S)
            integral = Fraction(0)                               # of g over the circle, exact
            for a, p in enumerate(S):
                length, met = mu[p], [p]
                for v in S[a + 1:] + S[:a]:
                    if any(adj[v][u] for u in met):
                        integral += mu[p] * length - mu[p] ** 2 / 2
                        break
                    met.append(v)
                    length += mu[v]
                else:
                    integral += mu[p] * m
            J = Fraction(arc_twoJ(seq, w)) / 2
            assert 0 <= J <= integral
            wO = sum(w[b] for b in O)
            C = s * s / 50 + (m * (3 * s / 10 - wO) - J) / 5
            assert cost200_arc(O, seq, w) == 200 * C
            arcs += 1
            if m and wO <= 2 * s / 5 and wO + m >= s / 2 and C <= s * s / 50:
                # Lemma 9: some window of length h on the circle costs at most s^2/50. The cost
                # is piecewise quadratic and concave or not, so only breakpoints are tried.
                arcs_used += 1
                h, cuts, t = s / 2 - wO, [Fraction(0)], Fraction(0)
                for v in S:
                    t += mu[v]
                    cuts.append(t)
                starts = {c % m for c in cuts} | {(c - h) % m for c in cuts}

                def window(x):
                    f = [mu[v] if block[v] in O else Fraction(0) for v in range(n)]
                    for v, lo, hi in zip(S, cuts, cuts[1:]):
                        for sh in (0, m):
                            f[v] += max(Fraction(0), min(hi + sh, x + h) - max(lo + sh, x))
                    return cost(f)
                st = sorted(starts)
                fine = st + [(a + (b - a) * i / 8) for a, b in zip(st, st[1:] + [m]) for i in range(1, 8)]
                best = min(window(x) for x in fine)
                assert best <= s * s / 50 * Fraction(101, 100), (best, s * s / 50)
        # Lemma 15: the block table and orientation are kept, checked in group()
    print("selftest ok: %d rounds, %d (T,P), %d arc bounds (%d with the conclusion of Lemma 14), "
          "%d tight inequalities" % (rounds, tps, arcs, arcs_used, tight))


def main(argv):
    if argv and argv[0] == "--selftest":
        selftest(*[int(x) for x in argv[1:3]])
        return 0
    shard, shards = 0, 1
    if len(argv) == 3 and argv[1] == "--shard":
        shard, shards = map(int, argv[2].split("/"))
        need(0 <= shard < shards, "bad shard")
        argv = argv[:1]
    if len(argv) != 1:
        print(__doc__)
        return 2
    try:
        bad = verify(argv[0], shard, shards)
    except Exception as e:                                       # anything unexpected rejects
        bad = ["%s: %s" % (type(e).__name__, e)]
    for b in bad:
        print("REJECT:", b)
    if bad:
        return 1
    if shards > 1:
        print("shard %d/%d has no objection (this is not an ACCEPT)" % (shard, shards))
        return 0
    print("ACCEPT")
    return 0


if __name__ == "__main__":
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(100000)
    sys.exit(main(sys.argv[1:]))
