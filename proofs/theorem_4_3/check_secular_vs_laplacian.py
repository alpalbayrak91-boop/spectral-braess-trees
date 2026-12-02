#!/usr/bin/env python3
"""(3) Closed-form secular roots vs. true Laplacian eigenvalues, k=3..40, mpmath 50 digits.
Also lambda_2 checks and the gains / R(k)."""
import sys, mpmath as mp
from common import *
mp.mp.dps = 50
KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 40
ms, mf = mu_sym(), mu_fork()
Rinf = (mf - mp.mpf(9)/2)/(ms - mp.mpf(9)/2)
print('mu_sym =', mp.nstr(ms, 30)); print('mu_fork=', mp.nstr(mf, 30)); print('R_inf  =', mp.nstr(Rinf, 30))
brackets = {'S': (4.3, 4.5), 'Gs': (4.5, ms), 'F': (4.4, 4.9), 'Gf': (4.6, 5.6)}
worst = 0
for k in range(3, KMAX+1):
    G = graphs(k); ev = {}
    for name, (n, E) in G.items():
        ev[name] = sorted(mp.eigsy(laplacian(n, E), eigvals_only=True))
    th = 2 - 2*mp.cos(mp.pi/(2*k+1))
    row = {}
    for name, f in [('S', F_S), ('Gs', F_Gs), ('F', F_F), ('Gf', F_Gf)]:
        lo, hi = brackets[name]
        root = mp.findroot(lambda x: f(x, k), (mp.mpf(lo), mp.mpf(hi)), solver='anderson')
        d = abs(root - ev[name][-1]); worst = max(worst, d); row[name] = (ev[name][-1], d)
    l2 = {nm: ev[nm][1] for nm in ev}
    assert abs(l2['S']-th) < mp.mpf(10)**-40 and abs(l2['Gs']-th) < mp.mpf(10)**-40 and abs(l2['F']-th) < mp.mpf(10)**-40
    assert abs(ev['S'][2]-th) < mp.mpf(10)**-40       # multiplicity 2 on S
    gs = ev['Gs'][-1]/ev['S'][-1] - 1
    gf = (ev['Gf'][-1]/ev['Gf'][1])/(ev['F'][-1]/ev['F'][1]) - 1
    print(f"k={k:2d} |root-eig| max={mp.nstr(max(v[1] for v in row.values()),3):>9} "
          f"lnS-4.5={mp.nstr(ev['S'][-1]-4.5,6):>11} lnF-4.5={mp.nstr(ev['F'][-1]-4.5,6):>11} "
          f"lnGs-mus={mp.nstr(ev['Gs'][-1]-ms,6):>11} lnGf-muf={mp.nstr(ev['Gf'][-1]-mf,6):>11} "
          f"l2(Gf)/th-1={mp.nstr(ev['Gf'][1]/th-1,4):>9} gain_s={mp.nstr(100*gs,8)}% gain_f={mp.nstr(100*gf,8)}% R={mp.nstr(gf/gs,10)}")
print('worst |closed-form root - Laplacian eigenvalue| =', mp.nstr(worst, 5))
