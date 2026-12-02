#!/usr/bin/env python3
"""Assembly of the gain / R(k) error bounds (Theorem 4.3(c)) from the certified bounds, with interval arithmetic,
plus a symbolic check of f_F(9/2)."""
import sympy as sp
from mpmath import iv, mp
iv.dps = 40; mp.dps = 40
U = sp.Symbol('U'); t = sp.Rational(-1, 2)
rN = t + U*(1-t**2)/(1+t*U); rc = t + U*(t**2-1)*(t**2+t-1)/(t*(t**3*(t**2-t-1) - U*(t**2+t-1)))
fF = sp.Rational(3) - sp.Rational(9, 2) - 2*rN - rc
print('f_F(9/2) =', sp.factor(sp.simplify(fF)), ' ; target U(117/2-90U)/((1-U/2)(1+40U)):',
      sp.simplify(fF - U*(sp.Rational(117,2)-90*U)/((1-U/2)*(1+40*U))) == 0)
ms = iv.mpf(['4.710150542619341888486386846575041592', '4.710150542619341888486386846575041593'])
mf = iv.mpf(['5.184387171407661333613127746496952015', '5.184387171407661333613127746496952016'])
a = iv.mpf(9)/2
tS = (2-ms + iv.sqrt((2-ms)**2-4))/2; tF = (2-mf + iv.sqrt((2-mf)**2-4))/2
rs, rf = tS**2, tF**2
gs_inf, gf_inf = ms/a - 1, mf/a - 1; Rinf = gf_inf/gs_inf
print('g_sym_inf =', iv.nstr(gs_inf, 12), ' g_fork_inf =', iv.nstr(gf_inf, 12), ' R_inf =', iv.nstr(Rinf, 15))
worst = 0
for k in range(4, 2001):
    eS, es, eF, ef = iv.mpf(5)/4*iv.mpf(4)**(-k), iv.mpf(33)/4*rs**k, 30*iv.mpf(4)**(-k), 116*rf**k
    x = 50*iv.pi**2/(2*k+1)**3
    gs_lo, gs_hi = (ms - es)/a - 1, ms/(a - eS) - 1
    gf_lo, gf_hi = mf*(1 - x)/(a + eF) - 1, (mf + ef)/a - 1
    # claimed simplified bounds
    b_gs = iv.mpf(11)/6*rs**k*(1 + iv.mpf(10)**-30) + iv.mpf(3)/10*iv.mpf(4)**(-k)   # (2/9)(33/4)=11/6 ; mu_s*(5/4)/(a(a-eS)) <= 0.3
    b_gf = iv.mpf('1.153')*(x + 7*iv.mpf(4)**(-k))
    d1, d2 = es/a, ms*eS/(a*(a - eS))          # = gs_inf-gs_lo, gs_hi-gs_inf (exact algebra, no cancellation)
    assert d1.b <= b_gs.a and d2.b <= b_gs.a, k
    d3, d4 = mf*(eF + a*x)/(a*(a + eF)), ef/a   # = gf_inf-gf_lo, gf_hi-gf_inf
    assert d3.b <= b_gf.a and d4.b <= b_gf.a, k
    # R bound: |R-Rinf| <= |gf-gfinf|/gs + gfinf |gs-gsinf| /(gs gsinf), gs >= gs_lo
    bR = b_gf/gs_lo + gf_inf*b_gs/(gs_lo*gs_inf)
    assert (bR*k**3).b <= 1700, (k, bR*k**3)
    worst = max(worst, (bR*k**3).b)
print('max_k k^3 * (assembled bound on |R(k)-R_inf|) over 4<=k<=2000:', mp.nstr(worst, 8), '(<= 1700)')
