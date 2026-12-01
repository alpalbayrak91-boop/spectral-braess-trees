#!/usr/bin/env python3
"""Exact / numerical checks of the individual statements of the paper.

Sections (all exact unless marked 'numerical'):
  [thm-s222]   Theorem 2.1: factorizations, eigenvector, root locations of q1.
  [prop-s321]  Proposition 2.2: factorization and the rational bracket chain.
  [prop-2pole] Proposition 3.1 (two-pole secular bounds): numerical soundness test on
               all chords of all trees with 4 <= n <= 12 (numpy eigh).
  [skkk]       Section 4: spider S(k,k,k) chords (exact signs via certify_census.exact_sign).
  [conj-fork]  Conjecture 4.1: numerical evidence for 3 <= k <= 30, exact multiplicity of the
               minimal polynomial of 2 - 2cos(pi/(2k+1)) for 3 <= k <= 12, exact facts about
               the cubics and the bounds on R_inf.
  [thm-star]   Theorem 5.1: symbolic Rayleigh quotients and the k = 3, 4 test vectors.

Usage:  python scripts/check_paper_claims.py [section ...]
Requirements: numpy, networkx, sympy, python-flint.
"""
import math
import os
import sys

import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from certify_census import TreeData, exact_sign  # noqa: E402

x = sp.symbols("x")


def lap_sym(n, edges):
    L = sp.zeros(n, n)
    for u, v in edges:
        L[u, u] += 1
        L[v, v] += 1
        L[u, v] -= 1
        L[v, u] -= 1
    return L


def count_roots(p, lo, hi):
    """number of distinct real roots of p in the half-open interval (lo, hi]."""
    return sp.Poly(p, x).count_roots(lo, hi) - (1 if sp.Poly(p, x).eval(lo) == 0 else 0)


def thm_s222():
    print("== [thm-s222] Theorem 2.1, S(2,2,2) + {0,4}")
    E0 = [(0, 1), (0, 2), (0, 3), (1, 4), (2, 5), (3, 6)]
    L0 = lap_sym(7, E0)
    L1 = lap_sym(7, E0 + [(0, 4)])
    p0 = sp.expand(L0.charpoly(x).as_expr())
    p1 = sp.expand(L1.charpoly(x).as_expr())
    print("p0 =", p0)
    print("p1 =", p1)
    print("factor p0:", sp.factor(p0))
    print("factor p1:", sp.factor(p1))
    q1 = x**4 - 11 * x**3 + 40 * x**2 - 55 * x + 21
    assert sp.expand(p0 - x * (x**2 - 3 * x + 1) ** 2 * (x**2 - 6 * x + 7)) == 0
    assert sp.expand(p1 - x * (x**2 - 3 * x + 1) * q1) == 0
    assert sp.expand(q1 - (x - 3) * (x**3 - 8 * x**2 + 16 * x - 7)) == 0
    print("q1 = (x-3)(x^3-8x^2+16x-7): OK")
    phi = (1 + sp.sqrt(5)) / 2
    lam2 = 2 - phi
    v = sp.Matrix([0, 0, 1, -1, 0, phi, -phi])
    r0 = sp.simplify(L0 * v - lam2 * v)
    r1 = sp.simplify(L1 * v - lam2 * v)
    print("L0 v - lam2 v =", list(r0), "; L1 v - lam2 v =", list(r1))
    assert all(sp.simplify(t) == 0 for t in list(r0) + list(r1))
    vbad = sp.Matrix([0, 0, phi - 1, 1 - phi, 0, phi, -phi])
    res = sp.N((L0 * vbad - lam2 * vbad).norm(), 6)
    print("printed (old) vector residual ||L0 v - lam2 v|| =", res, "(not an eigenvector)")
    for t in [0, 1, 2, 3, sp.Rational(1, 2), 6]:
        print("  q1(%s) = %s" % (t, q1.subs(x, t)))
    s2 = sp.sqrt(2)
    print("  q1(3+sqrt2) =", sp.expand(q1.subs(x, 3 + s2)))
    assert sp.expand(q1.subs(x, 3 + s2)) == -6 - 2 * s2
    print("  real roots of q1:", [sp.N(r, 10) for r in sp.real_roots(q1)])
    # root counts in the claimed intervals
    c = sp.Poly(x**3 - 8 * x**2 + 16 * x - 7, x)
    print("  cubic roots in (0,1):", c.count_roots(0, 1), " (2,3):", c.count_roots(2, 3),
          " (3+sqrt2, 6): numerically", [sp.N(r, 8) for r in sp.real_roots(c)])
    lam7_0 = 3 + s2
    roots1 = sorted(sp.real_roots(p1), key=lambda r: float(r))
    print("  lambda_2(L1) =", sp.N(roots1[1], 12), " lambda_7(L1) =", sp.N(roots1[-1], 12))
    Q0 = lam7_0 / lam2
    print("  Q0 =", sp.N(Q0, 9), " Q1 =", sp.N(roots1[-1] / lam2, 9),
          " gain % =", sp.N(100 * (roots1[-1] / lam7_0 - 1), 7))
    # the d = 3 chord {1,5}
    L2 = lap_sym(7, E0 + [(1, 5)])
    r2 = sorted(sp.real_roots(sp.expand(L2.charpoly(x).as_expr())), key=lambda r: float(r))
    print("  chord {1,5}: Q1 =", sp.N(r2[-1] / r2[1], 9), " gain % =",
          sp.N(100 * ((r2[-1] / r2[1]) / Q0 - 1), 7))


def prop_s321():
    print("== [prop-s321] Proposition 2.2, S(3,2,1) + {0,5}")
    # hub 0; arm 3: 1-2-3; arm 2: 4-5; arm 1: 6
    E0 = [(0, 1), (1, 2), (2, 3), (0, 4), (4, 5), (0, 6)]
    L0 = lap_sym(7, E0)
    L1 = lap_sym(7, E0 + [(0, 5)])
    p0 = sp.expand(L0.charpoly(x).as_expr())
    p1 = sp.expand(L1.charpoly(x).as_expr())
    print("factor p0:", sp.factor(p0))
    print("factor p1:", sp.factor(p1))
    assert sp.expand(p1 - x * (x - 1) * (x - 3) * (x**4 - 10 * x**3 + 31 * x**2 - 32 * x + 7)) == 0
    e0 = np.linalg.eigvalsh(np.array(L0.tolist(), dtype=float))
    e1 = np.linalg.eigvalsh(np.array(L1.tolist(), dtype=float))
    print("  spec L0 (numerical):", np.round(e0, 6))
    print("  spec L1 (numerical):", np.round(e1, 6))
    P0 = sp.Poly(p0, x)
    P1 = sp.Poly(p1, x)
    R = sp.Rational
    # p0 has a simple root at 0 and no root in (0, 13/50]  =>  lambda_2(L0) > 13/50
    c1 = P0.count_roots(0, R(13, 50)) - 1  # minus the root 0
    # all 7 roots of p0 are <= 217/50: count in (217/50, 10]
    c2 = P0.count_roots(R(217, 50), 20)
    # lambda_2(L1) < 3/10: p1 has exactly one root in (0, 3/10)  (0 itself is the simple root)
    c3 = P1.count_roots(0, R(3, 10)) - 1  # minus the root 0
    # lambda_7(L1) > 101/20: p1 has a root in (101/20, 7)
    c4 = P1.count_roots(R(101, 20), 20)
    print("  #roots p0 in (0,13/50] =", c1, "; #roots p0 in [217/50,20] =", c2,
          "; #roots p1 in (0,3/10] =", c3, "; #roots p1 in [101/20,20] =", c4)
    assert P0.eval(0) == 0 and P0.diff(x).eval(0) != 0 and c1 == 0 and c2 == 0
    assert P1.eval(0) == 0 and c3 == 1 and c4 == 1
    print("  217/13 =", float(R(217, 13)), "< 101/6 =", float(R(101, 6)), ":", R(217, 13) < R(101, 6))
    print("  Q0 =", round(e0[-1] / e0[1], 6), " Q1 =", round(e1[-1] / e1[1], 6),
          " gain % =", round(100 * ((e1[-1] / e1[1]) / (e0[-1] / e0[1]) - 1), 4))


def prop_2pole(nmax=12):
    import networkx as nx
    print("== [prop-2pole] Proposition 3.1 soundness test, 4 <= n <=", nmax, "(numerical)")
    checked = viol2 = violn = fires = 0
    pinned_nonpole = viol_r = r_checked = 0
    true_braess_fired_ok = 0
    for n in range(4, nmax + 1):
        for G in nx.nonisomorphic_trees(n):
            E = sorted((min(a, b), max(a, b)) for a, b in G.edges())
            L = np.zeros((n, n))
            for a, b in E:
                L[a, a] += 1
                L[b, b] += 1
                L[a, b] -= 1
                L[b, a] -= 1
            ev, V = np.linalg.eigh(L)
            l2, ln = ev[1], ev[-1]
            es = set(E)
            for u in range(n):
                for v in range(u + 1, n):
                    if (u, v) in es:
                        continue
                    w = (V[u, :] - V[v, :]) ** 2
                    w2 = w[np.abs(ev - l2) < 1e-9].sum()
                    wn = w[np.abs(ev - ln) < 1e-9].sum()
                    if w2 <= 1e-12 or wn <= 1e-12:
                        continue
                    L1 = L.copy()
                    L1[u, u] += 1
                    L1[v, v] += 1
                    L1[u, v] -= 1
                    L1[v, u] -= 1
                    e1 = np.linalg.eigvalsh(L1)
                    checked += 1
                    # (x-l2)(x-ln) - w2 (x-ln) - wn (x-l2) = 0, smaller root
                    b = -(l2 + ln) - (w2 + wn)
                    c = l2 * ln + w2 * ln + wn * l2
                    l2hat = (-b - math.sqrt(b * b - 4 * c)) / 2
                    # (x-l2)(x-ln) - (2-wn)(x-ln) - wn (x-l2) = 0, larger root
                    W = 2 - wn
                    b = -(l2 + ln) - (W + wn)
                    c = l2 * ln + W * ln + wn * l2
                    lnhat = (-b + math.sqrt(b * b - 4 * c)) / 2
                    if l2hat < e1[1] - 1e-9:
                        viol2 += 1
                    # case lambda_2(L1) = nu_j (j >= 3) with W_j = 0 (not a root of g)
                    for nu in np.unique(np.round(ev[ev > l2 + 1e-9], 9)):
                        Wj = w[np.abs(ev - nu) < 1e-8].sum()
                        if Wj < 1e-12 and abs(e1[1] - nu) < 1e-9:
                            pinned_nonpole += 1
                            break
                    # the root r of g in (nu_2, next pole) is an upper bound for lambda_2(L1)
                    if n <= 9:
                        groups = []
                        for lam, wl in zip(ev, w):
                            if lam < 1e-9:
                                continue
                            if groups and abs(lam - groups[-1][0]) < 1e-8:
                                groups[-1][1] += wl
                            else:
                                groups.append([lam, wl])
                        nus = np.array([g_[0] for g_ in groups])
                        Ws = np.array([g_[1] for g_ in groups])
                        P, Wp = nus[Ws > 1e-12], Ws[Ws > 1e-12]
                        if len(P) >= 2 and abs(P[0] - l2) < 1e-7:
                            lo_, hi_ = P[0], P[1]
                            for _ in range(200):
                                mid = 0.5 * (lo_ + hi_)
                                if 1 + np.sum(Wp / (P - mid)) < 0:
                                    lo_ = mid
                                else:
                                    hi_ = mid
                            r_checked += 1
                            if e1[1] > hi_ + 1e-7 or hi_ > l2hat + 1e-7:
                                viol_r += 1
                    if lnhat > e1[-1] + 1e-9:
                        violn += 1
                    if ln * l2hat < lnhat * l2:
                        fires += 1
                        if e1[-1] / e1[1] > ln / l2:
                            true_braess_fired_ok += 1
    print("  chords tested (w2 > 0, wn > 0):", checked)
    print("  violations of lambda_2(L1) <= l2hat:", viol2, "; of lambda_n(L1) >= lnhat:", violn)
    print("  certificate fires on", fires, "chords; of these truly Braess:", true_braess_fired_ok)
    print("  chords with lambda_2(L1) = nu_j (j >= 3, W_j = 0), i.e. not a secular root:", pinned_nonpole)
    print("  n <= 9: chords checked for lambda_2(L1) <= r <= l2hat (r = first secular root above nu_2):",
          r_checked, " violations:", viol_r)
    # explicit example: P_4 + chord between its ends = C_4
    L = np.array([[1, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 1]], dtype=float)
    ev, V = np.linalg.eigh(L)
    w = (V[0, :] - V[3, :]) ** 2
    L1 = L.copy()
    L1[0, 0] += 1
    L1[3, 3] += 1
    L1[0, 3] -= 1
    L1[3, 0] -= 1
    print("  P4 + {0,3} = C4: nu =", np.round(ev[1:], 6), " W =", np.round(w[1:], 6),
          " lambda_2(C4) =", round(np.linalg.eigvalsh(L1)[1], 6))


def spider(arms):
    edges = []
    idx = 1
    arm_v = []
    for a in arms:
        prev = 0
        vs = []
        for _ in range(a):
            edges.append((prev, idx))
            vs.append(idx)
            prev = idx
            idx += 1
        arm_v.append(vs)
    return idx, edges, arm_v


def forked(k):
    n, edges, av = spider([k, k, k])
    c = av[2]
    edges = [e for e in edges if e != (c[k - 2], c[k - 1])] + [(c[k - 3], c[k - 1])]
    return n, edges, av


def lapf(n, edges):
    L = np.zeros((n, n))
    for a, b in edges:
        L[a, a] += 1
        L[b, b] += 1
        L[a, b] -= 1
        L[b, a] -= 1
    return L


def gain(L, u, v):
    e0 = np.linalg.eigvalsh(L)
    L1 = L.copy()
    L1[u, u] += 1
    L1[v, v] += 1
    L1[u, v] -= 1
    L1[v, u] -= 1
    e1 = np.linalg.eigvalsh(L1)
    return (e1[-1] / e1[1]) / (e0[-1] / e0[1]) - 1, e0, e1


def skkk():
    print("== [skkk] S(k,k,k): exact signs of three chord types (k = 2..8)")
    for k in range(2, 9):
        n, E, av = spider([k, k, k])
        E = sorted((min(a, b), max(a, b)) for a, b in E)
        td = TreeData(n, E)
        L = lapf(n, E)
        row = []
        for name, (u, v) in [("leaf-leaf d=2k", (av[0][k - 1], av[1][k - 1])),
                             ("(a_k,b_{k-1}) d=2k-1", (av[0][k - 1], av[1][k - 2])),
                             ("(a_{k-1},b_{k-1}) d=2k-2", (av[0][k - 2], av[1][k - 2]))]:
            g, _, _ = gain(L, u, v)
            s, how = exact_sign(td, min(u, v), max(u, v))
            row.append("%s: %+.4f%% sign=%s (%s)" % (name, 100 * g, s, how))
        print("  k=%d n=%d  " % (k, n) + " | ".join(row))
    # S(6,6,6) best d=10 chord (numerical)
    n, E, av = spider([6, 6, 6])
    L = lapf(n, E)
    g, _, _ = gain(L, av[0][4], av[1][4])
    print("  S(6,6,6) chord (a_5,b_5), d=10: gain %+.4f%% (numerical)" % (100 * g))


def minpoly_target(k):
    from flint import fmpz_poly
    m = fmpz_poly.cos_minpoly(4 * k + 2)  # minimal polynomial of 2cos(2pi/(4k+2))
    return m(fmpz_poly([2, -1]))


def conj_fork(kmax=30):
    from flint import fmpz_mat
    print("== [conj-fork] Conjecture 4.1 evidence")
    print("   k   n  gain_fork%  gain_sym%   R(k)   lam_n(T_fork) lam_n(T_fork+e)  (l3-l2)/l2  mult")
    for k in range(3, kmax + 1):
        n, E, av = forked(k)
        L = lapf(n, E)
        gf, e0, e1 = gain(L, av[0][k - 1], av[2][k - 3])
        ns, Es, avs = spider([k, k, k])
        gs, _, _ = gain(lapf(ns, Es), avs[0][k - 2], avs[1][k - 2])
        mult = "-"
        if k <= 12:
            Li = [[int(round(t)) for t in row] for row in L]
            p = fmpz_mat(n, n, [t for row in Li for t in row]).charpoly()
            mp = minpoly_target(k)
            m = 0
            while (p % mp).is_zero():
                p = p // mp
                m += 1
            t = 2 - 2 * math.cos(math.pi / (2 * k + 1))
            mult = "%d%s" % (m, "" if abs(e0[1] - t) < 1e-10 else " (NOT lambda_2!)")
        print("  %2d %3d  %9.5f  %9.5f  %7.4f  %.6f      %.6f       %.3e  %s" % (
            k, n, 100 * gf, 100 * gs, gf / gs, e0[-1], e1[-1], (e0[2] - e0[1]) / e0[1], mult))
    mu = sp.symbols("mu")
    cf = mu**3 - 6 * mu**2 + 5 * mu - 4
    cs = 2 * mu**3 - 12 * mu**2 + 13 * mu - 4
    rf = sp.real_roots(cf)
    rs = sp.real_roots(cs)
    print("  real roots of mu^3-6mu^2+5mu-4:", [sp.N(r, 12) for r in rf])
    print("  real roots of 2mu^3-12mu^2+13mu-4:", [sp.N(r, 12) for r in rs])
    mf, ms = rf[-1], rs[-1]
    Rinf = (mf - sp.Rational(9, 2)) / (ms - sp.Rational(9, 2))
    print("  mu_fork/(9/2)-1 = %s%%, mu_sym/(9/2)-1 = %s%%, R_inf = %s" % (
        sp.N(100 * (mf / sp.Rational(9, 2) - 1), 8), sp.N(100 * (ms / sp.Rational(9, 2) - 1), 8),
        sp.N(Rinf, 12)))
    lo, hi = sp.Rational(32564, 10000), sp.Rational(32569, 10000)
    print("  32564/10000 < R_inf < 32569/10000:", bool(lo < Rinf) and bool(Rinf < hi))
    # infinite-arm heuristic for 9/2: hub degree 3, geometric decay ratio -t on arms
    t = sp.symbols("t", positive=True)
    sol = sp.solve(sp.Eq(2 + t + 1 / t, 3 + 3 * t), t)
    print("  infinite 3-arm spider localized mode: t =", sol, " lambda =", [2 + s + 1 / s for s in sol])


def thm_star():
    print("== [thm-star] Theorem 5.1")
    k, f0 = sp.symbols("k f0")
    a, c, b = k - 2, -4, 0
    dorth = sp.expand(k * b + 4 * a + (k - 2) * c)
    num = sp.expand(2 * (b - a) ** 2 + (k - 2) * (b - c) ** 2)
    den = sp.expand(k * b**2 + 4 * a**2 + (k - 2) * c**2)
    m = k - 2
    print("  D-orthogonality:", dorth)
    print("  numerator - (2(k-2)^2+16(k-2)) =", sp.expand(num - (2 * m**2 + 16 * m)))
    print("  denominator - (4(k-2)^2+16(k-2)) =", sp.expand(den - (4 * m**2 + 16 * m)))
    print("  ratio simplifies to", sp.factor(sp.cancel(num / den)))
    print("  den - num =", sp.factor(den - num))
    assert sp.simplify(num / den - (k + 6) / (2 * k + 4)) == 0
    for kk in (3, 4):
        print("  k=%d: (k+6)/(2k+4) = %s" % (kk, sp.Rational(kk + 6, 2 * kk + 4)))
    for kk, (bb, aa, cc) in ((3, (-1, 2, -5)), (4, (-1, 3, -4))):
        d_ = kk * bb + 4 * aa + (kk - 2) * cc
        n_ = 2 * (bb - aa) ** 2 + (kk - 2) * (bb - cc) ** 2
        dn = kk * bb**2 + 4 * aa**2 + (kk - 2) * cc**2
        print("  k=%d vector (hub, chord leaves, other leaves) = (%d, %d, %d): D-orth %d, Rayleigh %s"
              % (kk, bb, aa, cc, d_, sp.Rational(n_, dn)))
    # exact lambda_2 of normalized Laplacian of K_{1,k}+e for k = 2, 3, 4
    for kk in (2, 3, 4):
        n = kk + 1
        E = [(0, i) for i in range(1, n)] + [(1, 2)]
        A = sp.zeros(n, n)
        for u, v in E:
            A[u, v] = A[v, u] = 1
        deg = [sum(A[i, j] for j in range(n)) for i in range(n)]
        Dm = sp.diag(*[1 / sp.sqrt(d) for d in deg])
        N = sp.eye(n) - Dm * A * Dm
        ev = sorted(N.eigenvals().keys(), key=lambda r: float(sp.N(r)))
        print("  K_{1,%d}+e: normalized Laplacian eigenvalues" % kk, [sp.nsimplify(sp.simplify(e)) for e in ev])
    # star itself: lambda_2(N(K_{1,k})) = 1, e.g. k = 5
    n = 6
    A = sp.zeros(n, n)
    for i in range(1, n):
        A[0, i] = A[i, 0] = 1
    deg = [sum(A[i, j] for j in range(n)) for i in range(n)]
    Dm = sp.diag(*[1 / sp.sqrt(d) for d in deg])
    print("  K_{1,5}: normalized Laplacian eigenvalues", (sp.eye(n) - Dm * A * Dm).eigenvals())


SECTIONS = {"thm-s222": thm_s222, "prop-s321": prop_s321, "prop-2pole": prop_2pole,
            "skkk": skkk, "conj-fork": conj_fork, "thm-star": thm_star}

if __name__ == "__main__":
    for name in (sys.argv[1:] or list(SECTIONS)):
        SECTIONS[name]()
