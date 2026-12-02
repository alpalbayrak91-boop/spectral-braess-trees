#!/usr/bin/env python3
"""(1) Exact arithmetic for 3<=k<=KMAX: integer Laplacians -> characteristic polynomials (sympy, Berkowitz),
real-root isolation with rational intervals (sympy Poly.intervals). Independent of all closed forms."""
import sys
from fractions import Fraction as Fr
import sympy as sp
sys.path.insert(0, '.')
from common import graphs
x = sp.Symbol('x')
KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 12
EPS = Fr(1, 10**32)
def charpoly(n, E):
    M = sp.zeros(n, n)
    for u, v in E:
        M[u,u] += 1; M[v,v] += 1; M[u,v] -= 1; M[v,u] -= 1
    return sp.Poly(M.charpoly(x).as_expr(), x)
def roots_iv(P):
    out = []
    for (a, b), mult in P.intervals(eps=EPS):
        out += [(Fr(int(sp.numer(a)), int(sp.denom(a))), Fr(int(sp.numer(b)), int(sp.denom(b))))]*mult
    return sorted(out)
import mpmath as mp; mp.mp.dps = 40
for k in range(3, KMAX+1):
    G = graphs(k); res = {}
    for nm, (n, E) in G.items():
        P = charpoly(n, E); R = roots_iv(P)
        assert len(R) == n
        res[nm] = (R[1], R[-1], R[2])       # lambda_2, lambda_n, lambda_3 intervals
    th = 2 - 2*mp.cos(mp.pi/(2*k+1))
    f = lambda q: mp.mpf(q.numerator)/q.denominator
    for nm in ('S', 'Gs', 'F'):
        lo, hi = res[nm][0]; assert f(lo) - mp.mpf(10)**-30 <= th <= f(hi) + mp.mpf(10)**-30, (k, nm)
    lo, hi = res['S'][2]; assert f(lo) - mp.mpf(10)**-30 <= th <= f(hi) + mp.mpf(10)**-30
    # enclosures of the gains and R(k) from exact rational intervals
    (l2S, lnS), (l2Gs, lnGs), (l2F, lnF), (l2Gf, lnGf) = [(res[nm][0], res[nm][1]) for nm in ('S','Gs','F','Gf')]
    gs_lo = (lnGs[0]/l2Gs[1])/(lnS[1]/l2S[0]) - 1; gs_hi = (lnGs[1]/l2Gs[0])/(lnS[0]/l2S[1]) - 1
    gf_lo = (lnGf[0]/l2Gf[1])/(lnF[1]/l2F[0]) - 1; gf_hi = (lnGf[1]/l2Gf[0])/(lnF[0]/l2F[1]) - 1
    R_lo, R_hi = gf_lo/gs_hi, gf_hi/gs_lo
    print(f"k={k:2d} lam_n(S)={mp.nstr(f(lnS[0]),25)} lam_n(Gs)={mp.nstr(f(lnGs[0]),25)} lam_n(F)={mp.nstr(f(lnF[0]),25)} "
          f"lam_n(Gf)={mp.nstr(f(lnGf[0]),25)} lam_2(Gf)={mp.nstr(f(l2Gf[0]),25)}")
    print(f"      gain_sym={mp.nstr(100*f(gs_lo),20)}%  gain_fork={mp.nstr(100*f(gf_lo),20)}%  R(k) in [{mp.nstr(f(R_lo),22)}, {mp.nstr(f(R_hi),22)}]", flush=True)
