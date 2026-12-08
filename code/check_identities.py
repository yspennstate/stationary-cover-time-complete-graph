#!/usr/bin/env python3
"""Exact rational checks of the identities used in the paper.

Checked on random small networks (pure Python, fractions only):
  (a) the stationary set-hitting formula of Lemma 7.3:
        E_pi T_A = pi.a - D/n - Y_a(A)/D + (D - P_a(A))^2 / (D q(A));
  (b) q(A) = n - 1_C^T (B_CC)^{-1} 1_C  with B = I + L_U, C = V \\ A
      (the identity behind the path representation of Lemma 7.5);
  (c) the endpoint identity (3) of Lemma 2.2, k_i = 1/pi_i - 2 + J_ii/pi_i, for loopless chains,
      checked in the equivalent form pi_i E_pi T_i = Z_ii with Z = A^{-1} - Pi,
      A = I - P + 1 pi^T (Aldous-Fill Lemma 2.11) and the expansion
      A^{-1} = I + X + X A^{-1} X, X = P - 1 pi^T;
  (d) the inclusion-exclusion formula E_pi C = sum_A eps_A E_pi T_A against a
      direct visited-set recursion;
  (e) the holding identity E_{pi'} C' = t^T M t / (mu . t) in the proof of Lemma 2.7.
Run: python3 check_identities.py  (prints one line per check, exits 1 on failure)
"""
from fractions import Fraction as Fr
from itertools import combinations
import random, sys

random.seed(20261208)

def solve(M, b):
    n = len(M)
    A = [row[:] + [b[i]] for i, row in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c] / A[c][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]

def inv(M):
    n = len(M)
    cols = [solve(M, [Fr(int(i == j)) for i in range(n)]) for j in range(n)]
    return [[cols[j][i] for j in range(n)] for i in range(n)]

def hitting(w, A):
    """E_x T_A for the walk with conductances w (symmetric, zero diagonal)."""
    n = len(w); d = [sum(r) for r in w]
    C = [x for x in range(n) if x not in A]
    if not C:
        return [Fr(0)] * n
    M = [[(d[x] if x == y else 0) - w[x][y] for y in C] for x in C]
    h = solve(M, [d[x] for x in C])
    out = [Fr(0)] * n
    for k, x in enumerate(C):
        out[x] = h[k]
    return out

def cover_from(w, held=None):
    """E_x C by recursion over visited sets for the jump chain (held=None) or
    a held chain with holding probabilities held[x]."""
    n = len(w); d = [sum(r) for r in w]
    full = (1 << n) - 1
    memo = {}
    def f(S):  # returns vector g[x] = E(remaining time | visited S, at x in S)
        if S == full:
            return [Fr(0)] * n
        if S in memo:
            return memo[S]
        xs = [x for x in range(n) if S >> x & 1]
        idx = {x: k for k, x in enumerate(xs)}
        M = [[Fr(0)] * len(xs) for _ in xs]; b = [Fr(0)] * len(xs)
        for x in xs:
            i = idx[x]; M[i][i] += 1; b[i] += 1
            hold = held[x] if held else Fr(0)
            if hold:
                M[i][i] -= hold
            for y in range(n):
                if w[x][y]:
                    p = (1 - hold) * w[x][y] / d[x]
                    if S >> y & 1:
                        M[i][idx[y]] -= p
                    else:
                        b[i] += p * f(S | 1 << y)[y]
        g = solve(M, b)
        out = [Fr(0)] * n
        for x in xs:
            out[x] = g[idx[x]]
        memo[S] = out
        return out
    return [f(1 << x)[x] for x in range(n)]

def visits_before_cover(w):
    """M_ij = mu_i E_i #{k < C : X_k = j} for the jump chain."""
    n = len(w); d = [sum(r) for r in w]; vol = sum(d)
    full = (1 << n) - 1
    memo = {}
    def f(S, j):
        if S == full:
            return [Fr(0)] * n
        if (S, j) in memo:
            return memo[S, j]
        xs = [x for x in range(n) if S >> x & 1]
        idx = {x: k for k, x in enumerate(xs)}
        M = [[Fr(0)] * len(xs) for _ in xs]; b = [Fr(0)] * len(xs)
        for x in xs:
            i = idx[x]; M[i][i] += 1; b[i] += int(x == j)
            for y in range(n):
                if w[x][y]:
                    p = w[x][y] / d[x]
                    if S >> y & 1:
                        M[i][idx[y]] -= p
                    else:
                        b[i] += p * f(S | 1 << y, j)[y]
        g = solve(M, b)
        out = [Fr(0)] * n
        for x in xs:
            out[x] = g[idx[x]]
        memo[S, j] = out
        return out
    return [[Fr(d[i], vol) * f(1 << i, j)[i] for j in range(n)] for i in range(n)]

ok = True
def report(name, good):
    global ok
    ok &= good
    print(("PASS " if good else "FAIL ") + name)

for trial in range(4):
    n = 5 + trial % 2
    # conductances 1 + n U_ij with small rational U (Lemma 7.1 setting)
    U = [[Fr(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            U[i][j] = U[j][i] = Fr(random.randint(-9, 9), 10 * n)
    w = [[(1 + n * U[i][j]) if i != j else Fr(0) for j in range(n)] for i in range(n)]
    d = [sum(r) for r in w]; vol = sum(d); pi = [x / vol for x in d]
    v = [sum(U[i]) for i in range(n)]; vbar = sum(v) / n; D = vol / n
    LU = [[(v[i] if i == j else 0) - U[i][j] for j in range(n)] for i in range(n)]
    B = [[(1 if i == j else 0) + LU[i][j] for j in range(n)] for i in range(n)]
    G = inv(B)
    a = [sum(G[i][k] * (v[k] - vbar) for k in range(n)) for i in range(n)]
    pia = sum(pi[i] * a[i] for i in range(n))
    good_a = good_b = True
    ET = {}
    for k in range(1, n + 1):
        for A in combinations(range(n), k):
            KA = inv([[G[i][j] for j in A] for i in A])
            q = sum(sum(r) for r in KA)
            Pa = sum(KA[s][t] * a[A[t]] for s in range(k) for t in range(k))
            Ya = sum(a[A[s]] * KA[s][t] * a[A[t]] for s in range(k) for t in range(k))
            formula = pia - D / n - Ya / D + (D - Pa) ** 2 / (D * q)
            h = hitting(w, set(A))
            direct = sum(pi[x] * h[x] for x in range(n))
            ET[A] = direct
            good_a &= (formula == direct)
            C = [x for x in range(n) if x not in A]
            if C:
                BCC = [[B[x][y] for y in C] for x in C]
                s = sum(solve(BCC, [Fr(1)] * len(C)))
                good_b &= (q == n - s)
            else:
                good_b &= (q == n)
    report(f"set-hitting formula, Lemma 7.3, n={n}, trial {trial}", good_a)
    report(f"q(A) = n - 1^T B_CC^-1 1, n={n}, trial {trial}", good_b)
    # (c) endpoint identity
    P = [[w[i][j] / d[i] for j in range(n)] for i in range(n)]
    Amat = [[(1 if i == j else 0) - P[i][j] + pi[j] for j in range(n)] for i in range(n)]
    Ai = inv(Amat)
    X = [[P[i][j] - pi[j] for j in range(n)] for i in range(n)]
    XAX = [[sum(X[i][k] * Ai[k][l] * X[l][j] for k in range(n) for l in range(n)) for j in range(n)] for i in range(n)]
    good_c = True
    for i in range(n):
        Zii = Ai[i][i] - pi[i]
        good_c &= (pi[i] * ET[(i,)] == Zii)
        good_c &= (Ai[i][i] == 1 + X[i][i] + XAX[i][i])
        good_c &= (ET[(i,)] == 1 / pi[i] - 2 + XAX[i][i] / pi[i])
    report(f"endpoint identity (3), n={n}, trial {trial}", good_c)
    # (d) inclusion-exclusion vs recursion
    EC = cover_from(w)
    stat = sum(pi[x] * EC[x] for x in range(n))
    ie = sum((-1) ** (len(A) + 1) * ET[A] for A in ET)
    report(f"inclusion-exclusion = visited-set recursion, n={n}, trial {trial}", stat == ie)
    # (e) holding identity
    if n == 5:
        t = [Fr(random.randint(2, 5), random.randint(1, 2)) for _ in range(n)]
        t = [max(x, Fr(1)) for x in t]
        held = [1 - 1 / x for x in t]
        ECh = cover_from(w, held)
        mu = pi
        pih = [mu[i] * t[i] for i in range(n)]; Z = sum(pih); pih = [x / Z for x in pih]
        lhs = sum(pih[x] * ECh[x] for x in range(n))
        M = visits_before_cover(w)
        sym = all(M[i][j] == M[j][i] for i in range(n) for j in range(n))
        rhs = sum(t[i] * M[i][j] * t[j] for i in range(n) for j in range(n)) / Z
        report(f"holding identity and symmetry of M, n={n}, trial {trial}", sym and lhs == rhs)

sys.exit(0 if ok else 1)
