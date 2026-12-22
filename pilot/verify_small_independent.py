#!/usr/bin/env python3
"""
verify_small_independent.py -- independent re-check of the pilot.

Shares no code with halves_exhaustive.c: its own graph6 decoder, its own
subset enumeration (itertools), its own triangle test.  Reads graph6 lines
on stdin and prints  n, number of graphs, max over graphs of
h(G) = min_{|S|=floor(n/2)} e(G[S]), and the number of graphs violating
50*h(G) <= n^2.

Self-tests (run with --selftest):
  * must ACCEPT the balanced blow-up of C5 on 10 vertices (h = 2 = 100/50);
  * must REJECT K_10 (not triangle-free, h = 10 > 100/50).
"""
import itertools
import sys


def decode_g6(s):
    s = s.strip()
    data = [ord(c) - 63 for c in s]
    n = data[0]
    bits = []
    for x in data[1:]:
        for k in range(5, -1, -1):
            bits.append((x >> k) & 1)
    edges = set()
    t = 0
    for j in range(1, n):
        for i in range(j):
            if bits[t]:
                edges.add((i, j))
            t += 1
    return n, edges


def encode_g6(n, edges):
    bits = [1 if (i, j) in edges else 0 for j in range(1, n) for i in range(j)]
    while len(bits) % 6:
        bits.append(0)
    out = chr(63 + n)
    for k in range(0, len(bits), 6):
        out += chr(63 + int("".join(map(str, bits[k:k + 6])), 2))
    return out


def has_triangle(n, edges):
    nb = [set() for _ in range(n)]
    for i, j in edges:
        nb[i].add(j); nb[j].add(i)
    return any(nb[i] & nb[j] for i, j in edges)


def h(n, edges):
    best = None
    for S in itertools.combinations(range(n), n // 2):
        Ss = set(S)
        e = sum(1 for i, j in edges if i in Ss and j in Ss)
        if best is None or e < best:
            best = e
            if e == 0:
                break
    return best if best is not None else 0


def run(lines):
    n0, count, maxh, viol, tri = None, 0, -1, 0, 0
    for line in lines:
        if not line.strip() or line.startswith(">"):
            continue
        n, E = decode_g6(line)
        n0 = n if n0 is None else n0
        if has_triangle(n, E):
            tri += 1
        hv = h(n, E)
        if 50 * hv > n * n:
            viol += 1
        maxh = max(maxh, hv)
        count += 1
    return n0, count, maxh, viol, tri


def selftest():
    # balanced blow-up of C5 with classes of size 2
    cls = [v // 2 for v in range(10)]
    E = {(a, b) for a in range(10) for b in range(a + 1, 10) if (cls[b] - cls[a]) % 5 in (1, 4)}
    r1 = run([encode_g6(10, E)])
    K = {(a, b) for a in range(10) for b in range(a + 1, 10)}
    r2 = run([encode_g6(10, K)])
    ok = (r1[2] == 2 and r1[3] == 0 and r1[4] == 0) and (r2[3] == 1 and r2[4] == 1)
    print("selftest C5-blowup:", r1, " K10:", r2, " ->", "PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(0 if selftest() else 1)
    n, c, m, v, t = run(sys.stdin)
    print(f"n={n} graphs={c} max_h={m} violations={v} non_triangle_free={t}")
    sys.exit(1 if (v or t) else 0)
