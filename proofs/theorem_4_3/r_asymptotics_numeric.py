#!/usr/bin/env python3
"""[N] only: numerical behaviour of R_inf - R(k) and of lambda_2(F_k^+)/theta_k - 1 (numpy double; top eigenvalues
from the closed-form secular roots in mpmath)."""
import sys, math, numpy as np, mpmath as mp
sys.path.insert(0, '.')
from common import *
mp.mp.dps = 40
ms, mf = mu_sym(), mu_fork(); Rinf = (mf-4.5)/(ms-4.5)
print(' k   k^3*(R_inf-R(k))   k^3*(lam2(F+)/theta-1)   R(k)')
for k in [10, 20, 40, 80, 120, 160]:
    n, E = graphs(k)['Gf']
    L = np.zeros((n, n))
    for u, v in E: L[u,u] += 1; L[v,v] += 1; L[u,v] -= 1; L[v,u] -= 1
    l2 = np.linalg.eigvalsh(L)[1]
    th = 2 - 2*math.cos(math.pi/(2*k+1))
    root = lambda f, lo, hi: mp.findroot(lambda x: f(x, k), (mp.mpf(lo), mp.mpf(hi)), solver='anderson')
    lS, lGs, lF, lGf = root(F_S, 4.3, 4.5), root(F_Gs, 4.5, ms), root(F_F, 4.5, 4.99), root(F_Gf, mf, 5.45)
    gs = lGs/lS - 1; gf = (lGf/lF)*(mp.mpf(th)/mp.mpf(l2)) - 1; R = gf/gs
    print(f"{k:3d}   {float((Rinf-R)*k**3):12.4f}      {float((l2/th-1)*k**3):10.4f}            {mp.nstr(R, 12)}")
