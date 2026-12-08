#!/usr/bin/env python3
"""Exact stationary cover excess E_pi C - (n-1)H_{n-1} of the closest noncomplete
graphs of the census (Table 1 and Remark 9.2), by rational inclusion-exclusion over target sets.

Usage: python3 exact_leaders.py ../data/simple_census_summary.tsv
Prints n, graph6, exact excess, decimal value, and whether it equals the table entry.
"""
from fractions import Fraction as Fr
from itertools import combinations
import sys

def parse_g6(s):
    n = ord(s[0]) - 63
    adj = [[0] * n for _ in range(n)]
    bit = 0
    for j in range(1, n):
        for i in range(j):
            val = ord(s[1 + bit // 6]) - 63
            if (val >> (5 - bit % 6)) & 1:
                adj[i][j] = adj[j][i] = 1
            bit += 1
    return n, adj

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

def stationary_cover(n, adj):
    d = [sum(r) for r in adj]; vol = sum(d)
    total = Fr(0)
    for k in range(1, n):
        for A in combinations(range(n), k):
            C = [x for x in range(n) if x not in A]
            M = [[Fr(d[x] if x == y else 0) - adj[x][y] for y in C] for x in C]
            h = solve(M, [Fr(d[x]) for x in C])
            ET = sum(Fr(d[x], vol) * h[t] for t, x in enumerate(C))
            total += (-1) ** (k + 1) * ET
    return total  # the term A = V contributes zero

def harmonic(m):
    return sum(Fr(1, j) for j in range(1, m + 1))

if __name__ == "__main__":
    path = sys.argv[1] if len(sys.argv) > 1 else "../data/simple_census_summary.tsv"
    rows = [l.rstrip("\n").split("\t") for l in open(path)][1:]
    ok = True
    for r in rows:
        n, g6, exact = int(r[0]), r[4], r[6]
        if g6 == "-":
            continue
        nn, adj = parse_g6(g6)
        ex = stationary_cover(nn, adj) - (nn - 1) * harmonic(nn - 1)
        same = (str(ex) == exact)
        ok &= same
        print(f"{n}\t{g6}\t{ex}\t{float(ex):.12f}\t{'matches table' if same else 'MISMATCH'}")
    # complete graphs give excess exactly zero
    for n in range(2, 11):
        adj = [[int(i != j) for j in range(n)] for i in range(n)]
        z = stationary_cover(n, adj) - (n - 1) * harmonic(n - 1)
        ok &= (z == 0)
        print(f"{n}\tK_{n}\t{z}")
    sys.exit(0 if ok else 1)
