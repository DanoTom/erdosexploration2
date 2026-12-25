# Checks for the seventh part: stability at the other extremal sets S_q(R*). al = 1/sqrt(60), v* = 5/6 - sqrt(15)/5.
# usage: python3 ksq.py   (about a minute)
import math, numpy as np
al = 1 / math.sqrt(60); v = 5 / 6 - math.sqrt(15) / 5
def G(y):
    f = np.floor(y); u = y - f
    return f / 2 + np.where(u <= 0.5, u - u * u, u * u - u + 0.5)
# (a) representation functions: r_{S_q(R*)}(x) = r_{R*}(qx), by FFT on a grid of cell centres (q x lands on the grid, so the
#     discrete identity is exact and only rounding is left)
N = 120000; x = (np.arange(N) + 0.5) / N
def ind_Rstar(y): y = y % 1.0; return (((y > al) & (y < 2 * al)) | ((y > 1 - 2 * al) & (y < 1 - al))).astype(float)
conv = lambda f: np.real(np.fft.ifft(np.fft.fft(f) ** 2)) / N     # index k <-> point (k + 1)/N
r1 = conv(ind_Rstar(x)); pts = (np.arange(N) + 1) / N
for q in (2, 3):
    rq = conv(ind_Rstar(q * x))
    # r_{R*}(q * pts[k]) by linear interpolation of r1 (r1 is Lipschitz with constant 2)
    y = (q * pts) % 1.0; k = y * N - 1; k0 = np.floor(k).astype(int) % N; fr = k - np.floor(k)
    rint = (1 - fr) * r1[k0] + fr * r1[(k0 + 1) % N]
    print('(a) q = %d: max |r_{S_q(R*)}(x) - r_{R*}(qx)| = %.1e on a grid of %d points' % (q, np.max(np.abs(rq - rint)), N))
# (b) push-forwards of random maximal sum-free cell sets: property P1 and T_R(qm) = T_{h_q}(m)
#     cell model: N cells (i/N, (i+1)/N); a union C is sum-free iff no i, j, k in C with k = i + j or i + j + 1 (mod N)
rng = np.random.default_rng(1)
def random_maximal(N):
    C = np.zeros(N, bool); order = rng.permutation(N // 2)
    for a in order:
        b = N - 1 - a; D = C.copy(); D[a] = D[b] = True; J = np.flatnonzero(D)
        ok = True
        for c in (a, b):
            if D[(c + J) % N].any() or D[(c + J + 1) % N].any() or D[(c - J) % N].any() or D[(c - J - 1) % N].any(): ok = False; break
        if ok: C = D
    return C
def cellint(N, m): e = np.arange(N + 1) / N; return (G(m * e[1:]) - G(m * e[:-1])) / m     # integral of 1 - 2||m t|| over each cell
viol = 0; checks = 0; terr = 0.0; nsets = 0
for Ncell in (151, 211, 307):
    I = {m: cellint(Ncell, m) for m in range(1, 13)}
    for rep in range(12):
        C = random_maximal(Ncell); nsets += 1
        for q in (2, 3, 4):
            # sample points away from cell boundaries; h_q as a function on T
            P = rng.random(400); Tt = rng.random(400)
            def hval(u):
                s = np.zeros_like(u)
                for k in range(q): s += C[np.floor((((u + k) / q) % 1.0) * Ncell).astype(int) % Ncell]
                return s / q
            hx = hval(P); ht = hval(Tt); hxt = hval((P[:, None] + Tt[None, :]) % 1.0)
            sel = hx > 0; checks += int(sel.sum()) * len(Tt)
            viol += int(np.sum(hxt[sel] + ht[None, :] > 1 + 1e-12))
            # T_R(q m) = int h_q g_m, by Monte Carlo-free quadrature: fine grid of 200 points per cell
            g = (np.arange(Ncell * 200) + 0.5) / (Ncell * 200); hg = hval(g)
            for m in (1, 2, 3):
                lhs = float(I[q * m][C].sum()) if q * m <= 12 else None
                rhs = float(np.mean(hg * (1 - 2 * np.abs(((m * g) + 0.5) % 1.0 - 0.5))))
                if lhs is not None: terr = max(terr, abs(lhs - rhs))
print('(b) %d random maximal sum-free cell sets (N = 151, 211, 307), q = 2, 3, 4: %d pairs (x, t) with h_q(x) > 0, violations of P1: %d' % (nsets, checks, viol))
print('    max |T_R(qm) - int h_q g_m| over m = 1, 2, 3 (quadrature on 200 points per cell): %.1e' % terr)
