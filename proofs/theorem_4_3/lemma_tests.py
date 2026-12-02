#!/usr/bin/env python3
"""(3) Counterexample search for every lemma of Appendix A (main.tex), k = 3..200 (mpmath, >= 50 digits;
precision raised with k so that the exponentially small quantities are resolved).
Eigenvalues of the full Laplacians for k<=200 are taken in double precision (numpy) only for the
lambda_2 / beta checks; all closed-form checks are in mpmath."""
import sys, random, math
import mpmath as mp, numpy as np
sys.path.insert(0, '.')
from common import *
random.seed(1)
KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200
fails = []
def check(cond, msg):
    if not cond: fails.append(msg); print('FAIL', msg)

# --- direct recursions (independent of the closed forms) ---------------------------------
def arm_ratio_direct(lam, Lr, leaf):
    """x along a path arm of length Lr from its far end back to v: returns x_{p1}/x_v."""
    # far end p_Lr: leaf -> (1-lam) x_L = x_{L-1};  Dirichlet -> (2-lam) x_L = x_{L-1}
    x_next, x_cur = mp.mpf(0), mp.mpf(1)            # x_{L+1} (unused), x_L
    d_end = 1 if leaf else 2
    x_prev = (d_end - lam)*x_cur                    # x_{L-1}  (or x_v if Lr==1)
    seq = [x_cur, x_prev]
    for _ in range(Lr-1):
        x_new = (2 - lam)*seq[-1] - seq[-2]
        seq.append(x_new)
    return seq[-2]/seq[-1]
def chain_from_f(lam, ell, h):
    """chain f=0..hub=ell with x_f=1, x_hub=h: solve tridiagonal system directly; return x_1, x_{ell-1}"""
    n = ell - 1
    if n == 0: return h, mp.mpf(1)
    M = mp.zeros(n, n); rhs = mp.matrix(n, 1)
    for i in range(n):
        M[i,i] = 2 - lam
        if i > 0: M[i,i-1] = -1
        if i < n-1: M[i,i+1] = -1
    rhs[0] += 1; rhs[n-1] += h          # (2-lam)x_i - x_{i-1} - x_{i+1} = 0
    sol = mp.lu_solve(M, -rhs*(-1))      # move boundary terms: (2-lam)x_i - x_{i-1}-x_{i+1}=0 -> M x = -(-bnd)
    return sol[0], sol[n-1]

PART = sys.argv[2] if len(sys.argv) > 2 else "all"   # "mpmath" | "numpy" | "all"
for k in (range(3, KMAX+1) if PART in ("all", "mpmath") else []):
    mp.mp.dps = max(50, 2*k + 50)   # resolves t^(2L) for L<=k+1 and lambda<=7
    ms, mf = mu_sym(), mu_fork()
    # Lemma 2 (arm m-functions) at random lambda > 4
    for _ in range(2):
        lam = 4 + mp.mpf(random.random())*3; t = t_of(lam)
        for Lr in (1, 2, k-3 if k > 3 else 1, k, k+1):
            check(abs(arm_ratio_direct(lam, Lr, True) - rN(t, Lr)) < mp.mpf(10)**(-40), f'rN k={k} L={Lr}')
            check(abs(arm_ratio_direct(lam, Lr, False) - rD(t, Lr)) < mp.mpf(10)**(-40), f'rD k={k} L={Lr}')
            check(rN(t, Lr) > t and rD(t, Lr) > t, f'r>t k={k}')
            # first inequality is an identity (equality), so allow rounding at the 1e-30 relative level
            tolr = 1 + mp.mpf(10)**-30
            check(rN(t, Lr) - t <= abs(t)**(2*Lr)*(1-t**2)/(1-abs(t)**(2*Lr+1))*tolr and rD(t, Lr) - t <= abs(t)**(2*Lr+1)*tolr, f'r-t bound k={k}')
    # Lemma 5 decomposition of E_k (G_f) vs direct chain solves, lambda in [5,5.4]
    if k <= 60:
        lam = 5 + mp.mpf(random.random())*mp.mpf(0.4); t = t_of(lam)
        # unknown hub value h: hub eq (3-lam)h = x^a_{ell-1}(h) + x^c_{ell-1}(h) + rN h, linear in h
        def hub_res(h):
            _, xa = chain_from_f(lam, k+1, h); _, xc = chain_from_f(lam, k-2, h)
            return (3-lam)*h - xa - xc - rN(t, k)*h
        r0, r1 = hub_res(mp.mpf(0)), hub_res(mp.mpf(1)); h = -r0/(r1 - r0)
        xa1, _ = chain_from_f(lam, k+1, h); xc1, _ = chain_from_f(lam, k-2, h)
        check(abs((xa1 + xc1 - 2*t) - E_fork_chord(t, k)) < mp.mpf(10)**(-35), f'E_k k={k}')
    # Lemma 4 r_c (Forked hub): direct back-substitution from the fork vertex, lambda in [4.4,4.9]
    lam = mp.mpf(4.4) + mp.mpf(random.random())/2; t = t_of(lam)
    xf = mp.mpf(1); xprev_virtual = (1+lam)/(1-lam)*xf            # x_{m+1} virtual
    seq = [xprev_virtual, xf]
    for _ in range(k-2):                                          # walk to hub (m = k-2 steps)
        seq.append((2-lam)*seq[-1] - seq[-2])
    check(abs(seq[-2]/seq[-1] - r_c_fork(t, k)) < mp.mpf(10)**(-35), f'r_c k={k}')
    # Lemma 6 / Theorem: the four top eigenvalues (closed-form roots) obey the certified bounds
    tsq, tfq = t_of(ms)**2, t_of(mf)**2
    q4 = mp.mpf(1)/4
    def root(f, lo, hi): return mp.findroot(lambda x: f(x, k), (mp.mpf(lo), mp.mpf(hi)), solver='anderson')
    lS = root(F_S, 4.3, 4.5); lGs = root(F_Gs, 4.5, ms); lF = root(F_F, 4.5, 4.99); lGf = root(F_Gf, mf, 5.45)
    check(0 < 4.5 - lS <= mp.mpf(5)/4*q4**k, f'S bound k={k}')
    check(0 < ms - lGs <= mp.mpf(33)/4*tsq**k, f'Gs bound k={k}')
    check(0 < lF - 4.5 <= 30*q4**k, f'F bound k={k}')
    check(0 < lGf - mf <= 116*tfq**k, f'Gf bound k={k}')
    # monotonicity of each f_k across its bracket (sampled) -> unique root
    for f, lo, hi in [(F_S, 4.001, 6), (F_Gs, 4.001, 6), (F_F, 4.2361, 6), (F_Gf, 4.5001, 7)]:
        xs = [mp.mpf(lo) + (mp.mpf(hi)-mp.mpf(lo))*i/60 for i in range(61)]
        vs = [f(x, k) for x in xs]
        check(all(vs[i+1] < vs[i] for i in range(60)), f'monotone {f.__name__} k={k}')
    # Lemma 4 beta bounds: c-block of Forked (Sturm on symmetric reduction), hub component of G_f
    if k <= 200:
        # c-block: chain c1..c_{k-3} (diag 2), fork f (diag 3), merged leaf s (diag 1, coupling -sqrt2)
        m = k - 1
        d = [2]*(k-3) + [3, 1]; e = [-1]*(k-3) + [-mp.sqrt(2)]
        def sturm_count_above(c):   # number of eigenvalues > c (LDL^T inertia)
            cnt = 0; q = None
            for i in range(m):
                q = (d[i] - c) - ((e[i-1]**2)/q if i > 0 else 0)
                if q > 0: cnt += 1
            return cnt
        check(sturm_count_above(2 + mp.sqrt(5)) == 0, f'c-block beta k={k}')
        check(sturm_count_above(4) <= 1, f'c-block count k={k}')
    # Lemma 3 (lambda_2) : theta^fork >= theta (Sturm on the Dirichlet fork block, counting below theta)
    th = 2 - 2*mp.cos(mp.pi/(2*k+1))
    d = [2]*(k-3) + [3, 1]; e = [-1]*(k-3) + [-mp.sqrt(2)]
    cnt = 0; q = None
    for i in range(k-1):
        q = (d[i] - th) - ((e[i-1]**2)/q if i > 0 else 0)
        if q < 0: cnt += 1
    check(cnt == 0, f'theta_fork>=theta k={k}')
    if k % 10 == 0: print('k =', k, 'ok so far' if not fails else f'{len(fails)} fails', flush=True)

# --- full-Laplacian double-precision checks for lambda_2 and beta, k=3..KMAX
for k in (range(3, KMAX+1) if PART in ("all", "numpy") else []):
    G = graphs(k); ev = {}
    for nm, (n, E) in G.items():
        L = np.zeros((n, n))
        for u, v in E: L[u,u] += 1; L[v,v] += 1; L[u,v] -= 1; L[v,u] -= 1
        ev[nm] = np.linalg.eigvalsh(L)
    th = 2 - 2*math.cos(math.pi/(2*k+1)); tol = 1e-12
    check(abs(ev['S'][1]-th) < tol and abs(ev['S'][2]-th) < tol, f'lam2=lam3(S) k={k}')
    check(abs(ev['Gs'][1]-th) < tol, f'lam2(Gs) k={k}')
    check(abs(ev['F'][1]-th) < tol, f'lam2(F) k={k}')
    check(ev['Gf'][1] >= th - tol, f'lam2(Gf)>=th k={k}')
    check(ev['Gf'][1] <= ev['F'][2] + tol, f'lam2(Gf)<=lam3(F) k={k}')
    if k >= 4:
        check(ev['Gf'][1]/th <= 1/(1 - 50*math.pi**2/(2*k+1)**3) + tol, f'lam2 ratio bound k={k}')
    # beta of G_f: hub component (remove f = c_{k-2} and its two leaves)
    n, E = G['Gf']; f = 2*k + (k-2); drop = {f, 2*k + k - 1, 2*k + k}
    keep = [v for v in range(n) if v not in drop]; idx = {v: i for i, v in enumerate(keep)}
    L = np.zeros((n, n))
    for u, v in E: L[u,u] += 1; L[v,v] += 1; L[u,v] -= 1; L[v,u] -= 1
    H = L[np.ix_(keep, keep)]
    # beta(H) -> 9/2 from below like 4^-k, below double resolution for k >= ~27: allow 1e-12 in double,
    # and check the exact statement with the hub secular function of H in mpmath (Lemma 4(iv)).
    check(np.linalg.eigvalsh(H)[-1] < 4.5 + 1e-12, f'beta(Gf) double k={k}')
    mp.mp.dps = 2*k + 50
    for lamH in (mp.mpf(9)/2, mp.mpf('4.5000001'), mp.mpf(5), mp.mpf(6)):
        tH = t_of(lamH)
        check(3 - lamH - rN(tH, k) - rD(tH, k) - rD(tH, k-3) < 0, f'beta(Gf) secular k={k} lam={lamH}')
    if k % 20 == 0: print("numpy part k =", k, flush=True)
print('TOTAL FAILS:', len(fails))
