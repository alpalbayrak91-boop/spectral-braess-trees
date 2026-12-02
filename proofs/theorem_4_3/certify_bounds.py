#!/usr/bin/env python3
"""Rigorous (interval-arithmetic, mpmath.iv with outward rounding) certification of the
four top-eigenvalue bounds of Theorem 4.3(2) (main.tex), for ALL k >= 3:

  (S)  0 < 9/2 - lam_n(S(k,k,k))            <= C_S * (1/4)^k
  (Gs) 0 < mu_sym - lam_n(S(k,k,k)+{a_{k-1},b_{k-1}}) <= C_s * rho_s^k ,  rho_s = t(mu_sym)^2
  (F)  0 < lam_n(Forked) - 9/2              <= C_F * (1/4)^k
  (Gf) 0 < lam_n(Forked+{a_k,c_{k-2}}) - mu_fork <= C_f * rho_f^k , rho_f = t(mu_fork)^2

Structure (see main.tex, Appendix A.5): f_k = f_inf - U*g(t,U), U = t^(2k), lambda = 2 - t - 1/t.
 step 1: sign of f_k at mu for all k>=3 (g evaluated over U in [0, |t_mu|^6]).
 step 2: k = 3..K1-1: sign of f_k at a rigorous test point beyond mu -+ C rho^k.
 step 3: k >= K1: tail inequality C > (K/D) exp(2 sigma K1 C rho^K1) on an outer bracket J.
Every inequality is decided by interval enclosures; the script aborts on any failure."""
from fractions import Fraction as Fr
import mpmath as mp
from mpmath import iv
iv.dps = 60; mp.mp.dps = 60

def I(x):   # exact point interval from Fraction / int / str
    if isinstance(x, Fr): return iv.mpf(x.numerator)/iv.mpf(x.denominator)
    return iv.mpf(x)

def root_bracket(p, lo, hi, width=Fr(1, 10**45)):
    """exact rational bisection of a polynomial (coeff list, highest first) with sign change"""
    ev = lambda x: sum(c*x**(len(p)-1-i) for i, c in enumerate(p))
    lo, hi = Fr(lo), Fr(hi); slo = ev(lo) > 0
    assert (ev(hi) > 0) != slo and ev(lo) != 0 and ev(hi) != 0
    while hi - lo > width:
        m = (lo+hi)/2; v = ev(m)
        if v == 0: return m, m
        if (v > 0) == slo: lo = m
        else: hi = m
    return lo, hi

def t_pt(lam):          # t(lambda) for a point interval lambda > 4; t in (-1,0), increasing in lambda
    s = 2 - lam
    return (s + iv.sqrt(s*s - 4))/2
def t_rng(l1, l2):      # enclosure of t([l1,l2]) using monotonicity
    a, b = t_pt(I(l1)), t_pt(I(l2))
    return iv.mpf([a.a, b.b])

# ---------- the four families: f_inf, g(t,U), D-coefficients
def g_S(t, U):  return 3*(1 - t**2)/(1 + t*U)
def g_Gs(t, U): return -(1 - t**2)/(t**3 - t*U)                       # U/t^2 = t^(2k-2)
def g_F(t, U):  return 2*(1 - t**2)/(1 + t*U) + (t**2 - 1)*(t**2 + t - 1)/(t*(t**3*(t**2 - t - 1) - U*(t**2 + t - 1)))
def g_Gf(t, U):
    num = -(t**2-1)*(-2*U**2*t**3 - 4*U**2*t**2 + U*t**6 + 2*U*t**4 + 2*U*t**3 - 2*U*t + U - t**6 + 2*t**3 + 2*t**2 - 1)
    den = t*(-U**3*t**3 - 2*U**3*t**2 + U**2*t**6 - U**2*t + U**2 - U*t**6 + U*t**5 - U + 2*t**4 + t**3)
    return num/den
def finf(name, lam, t):
    return {'S': 3 - lam - 3*t, 'F': 3 - lam - 3*t,
            'Gs': 4 - lam - t + 1/(lam - 1), 'Gf': 4 - lam - 2*t + 2/(lam - 1)}[name]
def negderiv(name, lam, t):     # -f_inf'(lambda), decreasing in lambda
    tp = t**2/(1 - t**2)
    return {'S': 1 + 3*tp, 'F': 1 + 3*tp, 'Gs': 1 + tp + 1/(lam-1)**2, 'Gf': 1 + 2*tp + 2/(lam-1)**2}[name]
G = {'S': g_S, 'Gs': g_Gs, 'F': g_F, 'Gf': g_Gf}
def fk(name, lam, k):           # f_k at a point interval lam
    t = t_pt(lam); U = t**(2*k)
    return finf(name, lam, t) - U*G[name](t, U)

ms = root_bracket([2, -12, 13, -4], Fr(471015, 10**5), Fr(471016, 10**5))
mf = root_bracket([1, -6, 5, -4], Fr(518438, 10**5), Fr(518439, 10**5))
MU   = {'S': (Fr(9, 2), Fr(9, 2)), 'F': (Fr(9, 2), Fr(9, 2)), 'Gs': ms, 'Gf': mf}
SIDE = {'S': -1, 'Gs': -1, 'F': +1, 'Gf': +1}          # sign of lam_k - mu
CONST = {'S': Fr(5, 4), 'Gs': Fr(33, 4), 'F': Fr(30), 'Gf': Fr(116)}
BETA = {'S': 4, 'Gs': 4, 'F': Fr(4237, 1000), 'Gf': Fr(9, 2)}   # proven upper bounds for lam_max(L') (Lemma 4/5)
K1 = 40; W = Fr(1, 10**6); NSUB = 64

report = {}
for name in ['S', 'Gs', 'F', 'Gf']:
    mlo, mhi = MU[name]; C = CONST[name]; side = SIDE[name]
    tmu = t_rng(mlo, mhi); rho = tmu**2           # rho enclosure
    # ---- step 1: sign of f_k(mu) for all k >= 3 : f_k(mu) = -U g(t_mu,U), U in (0, |t_mu|^6]
    Umax = iv.mpf(abs(tmu.a))**6
    gmu = G[name](tmu, iv.mpf([0, Umax.b]))
    want = -side          # need sign(f_k(mu)) = -side? f decreasing: lam_k>mu iff f_k(mu)>0
    # f_k(mu) = f_inf(mu) - U g ; f_inf(mu)=0 exactly, so sign(f_k(mu)) = -sign(g)
    assert (gmu.b < 0) if side > 0 else (gmu.a > 0), (name, gmu)
    # ---- step 2: finite k
    for k in range(3, K1):
        eta = I(C)*rho**k
        if side < 0:
            lt = (I(mhi) - eta).b          # >= mu - C rho^k (mhi >= mu) ; need f_k(lt) > 0
            lt = iv.mpf(lt)
            assert lt.a > I(BETA[name]).b and lt.b < I(mlo).a
            v = fk(name, lt, k); assert v.a > 0, (name, k, v)
        else:
            lt = iv.mpf((I(mlo) + eta).a)  # <= mu + C rho^k (mlo <= mu) ; need f_k(lt) < 0
            assert lt.a > I(mhi).b
            v = fk(name, lt, k); assert v.b < 0, (name, k, v)
        # also the mu-side endpoint must lie above beta (Lemma 1 hypotheses)
        assert I(mlo).a > I(BETA[name]).b or name in ('S', 'Gs')
    # ---- step 3: tail k >= K1 on J = [mu - W, mu + W]
    J1, J2 = mlo - W, mhi + W
    assert J1 > Fr(BETA[name])
    tJ = t_rng(J1, J2)
    UJ = iv.mpf([0, (iv.mpf(abs(tJ.a))**(2*K1)).b])
    K = iv.mpf(0)
    a, b = tJ.a, tJ.b
    for i in range(NSUB):
        ti = iv.mpf([a + (b - a)*i/NSUB, a + (b - a)*(i + 1)/NSUB])
        gi = G[name](ti, UJ)
        K = iv.mpf(max(K.b, abs(gi).b))
    tR = t_pt(I(J2)); D = negderiv(name, I(J2), tR).a           # inf of -f' on J
    tL = t_pt(I(J1)); tprime_max = (tL**2/(1 - tL**2)).b
    sigma = tprime_max / abs(tmu).a
    lnr = -iv.log(rho).b
    assert K1 >= 1/lnr                                          # k rho^k decreasing for k>=K1
    eta1 = (I(C)*rho**K1).b
    assert eta1 <= I(W).a
    rhs = (K/D)*iv.exp(2*sigma*K1*eta1)
    assert I(C).a > rhs.b, (name, C, rhs)
    report[name] = dict(C=str(C), rho=mp.nstr(rho.mid, 12), K_over_D=mp.nstr((K/D).b, 10),
                        tail_rhs=mp.nstr(rhs.b, 10), g_at_mu=mp.nstr(gmu.mid, 8))
    print(f"[{name}] CERTIFIED for all k>=3:  C={C}  rho={mp.nstr(rho.mid,15)}  "
          f"(tail: K/D <= {mp.nstr((K/D).b,10)}, rhs <= {mp.nstr(rhs.b,10)})")
print('mu_sym  in', [mp.nstr(mp.mpf(x.numerator)/x.denominator, 40) for x in ms])
print('mu_fork in', [mp.nstr(mp.mpf(x.numerator)/x.denominator, 40) for x in mf])
print('ALL CERTIFIED')
