#!/usr/bin/env python3
"""Lemma 5 as FULL functions (not only at roots): closed-form secular functions vs. the Schur complement
Phi(lam) = M_vv - lam - b^T (M' - lam)^{-1} b computed directly from the Laplacian (mpmath 50 digits),
k = 3..12, random lambda above the threshold beta."""
import sys, random, mpmath as mp
sys.path.insert(0, '.')
from common import *
mp.mp.dps = 50; random.seed(7)
def schur(M, v, lam):
    n = M.rows; idx = [i for i in range(n) if i != v]
    Mp = mp.matrix(len(idx), len(idx)); b = mp.matrix(len(idx), 1)
    for i, a in enumerate(idx):
        b[i] = -M[a, v]
        for j, c in enumerate(idx): Mp[i, j] = M[a, c] - (lam if i == j else 0)
    y = mp.lu_solve(Mp, b)
    return M[v, v] - lam - sum(b[i]*y[i] for i in range(len(idx)))
worst = 0
for k in range(3, 13):
    G = graphs(k)
    LS = laplacian(*G['S']); LF = laplacian(*G['F']); LGf = laplacian(*G['Gf'])
    # antisymmetric-sector matrix M_k of S_k^+ (coordinates a_1..a_k)
    Mk = mp.zeros(k, k)
    for i in range(k):
        Mk[i, i] = 4 if i == k-2 else (1 if i == k-1 else 2)
        if i > 0: Mk[i, i-1] = -1
        if i < k-1: Mk[i, i+1] = -1
    f = 2*k + (k-2)
    for _ in range(8):
        cases = [('S', LS, 0, F_S, 4.0), ('Gs', Mk, k-2, F_Gs, 4.0), ('F', LF, 0, F_F, 4.237), ('Gf', LGf, f, F_Gf, 4.5)]
        for nm, M, v, fcl, lo in cases:
            lam = mp.mpf(lo) + (7 - mp.mpf(lo))*mp.mpf(random.random()) + mp.mpf('0.001')
            d = abs(schur(M, v, lam) - fcl(lam, k)); worst = max(worst, d)
            assert d < mp.mpf(10)**-40, (nm, k, lam, d)
print('k=3..12, 8 random lambda per family: max |closed form - Schur complement| =', mp.nstr(worst, 4))
