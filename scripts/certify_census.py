#!/usr/bin/env python3
"""Eigenratio Braess census on unlabeled trees with exact certification of near-ties.

For every unlabeled tree T on n vertices and every non-edge e = {u, v}, decide the sign of
    dQ = Q(T + e) - Q(T),   Q(G) = lambda_n(L(G)) / lambda_2(L(G)),
where L is the combinatorial Laplacian.  A chord is a Braess chord iff dQ > 0.

Two passes:

1. Floating point (numpy / LAPACK eigvalsh).  Every chord with |dQ / Q(T)| > BAND (default
   1e-6) is classified by the sign of the floating-point dQ.
2. Exact (python-flint).  Every chord with |dQ / Q(T)| <= BAND is classified with exact
   integer / ball arithmetic:
     p0, p1 = integer characteristic polynomials of L(T), L(T + e);
     f2, fn = irreducible factors of p0 vanishing at lambda_2(L(T)), lambda_n(L(T)).
   Since L(T + e) = L(T) + b b^T with b = e_u - e_v, interlacing gives
   lambda_2(L(T)) <= lambda_2(L(T + e)) and lambda_n(L(T)) <= lambda_n(L(T + e)).  Hence
     f2 | p1                                  <=>  lambda_2 unchanged;
     fn | p1 and h = p1 / fn^m has no real root above a rational a < lambda_n(L(T))
                                              ==>  lambda_n unchanged
       (root count by Descartes' rule after a Taylor shift; exact for real-rooted h);
     fn does not divide p1                    ==>  lambda_n strictly increases.
   (both unchanged -> dQ = 0; only lambda_n moves -> dQ > 0; only lambda_2 moves -> dQ < 0.)
   Otherwise all real roots are isolated with Arb balls (256-bit) and the sign of dQ is
   decided by ball arithmetic.  A chord whose sign cannot be decided is reported as
   UNRESOLVED (none occurred for 3 <= n <= 17).

With --exact-all every chord (not only the band) goes through the exact pass.

Residual assumption (without --exact-all): outside the band the floating-point sign is
trusted.  The backward error of LAPACK eigvalsh is of order 1e-13 * ||L||, at least five
orders of magnitude below the band; --sample K additionally re-checks K random chords
outside the band with ball arithmetic.

Trees: networkx.nonisomorphic_trees (default) or a sparse6 file (e.g. nauty gentreeg
output) via --trees FILE.

Usage:
    python scripts/certify_census.py 7 8 9 10 --exact-all
    python scripts/certify_census.py 11 12 13 --sample 200 --json out.json

Requirements: numpy, networkx, python-flint (tested with numpy 2.4, networkx 3.6,
python-flint 0.9).  License: MIT (see LICENSE).
"""
import argparse
import json
import os
import random
import sys
import time
from collections import deque

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import networkx as nx  # noqa: E402
import numpy as np  # noqa: E402
from flint import arb, ctx, fmpq, fmpz_mat, fmpz_poly  # noqa: E402

ctx.prec = 256


# ----------------------------------------------------------------------------- trees
def trees_networkx(n):
    for G in nx.nonisomorphic_trees(n):
        yield sorted((min(u, v), max(u, v)) for u, v in G.edges())


def trees_sparse6(path):
    with open(path, "rb") as f:
        for line in f:
            line = line.strip()
            if line:
                G = nx.from_sparse6_bytes(line)
                yield sorted((min(u, v), max(u, v)) for u, v in G.edges())


def all_distances(n, edges):
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    D = np.zeros((n, n), dtype=np.int64)
    for s in range(n):
        dist = [-1] * n
        dist[s] = 0
        q = deque([s])
        while q:
            x = q.popleft()
            for y in adj[x]:
                if dist[y] < 0:
                    dist[y] = dist[x] + 1
                    q.append(y)
        D[s] = dist
    return D


# ----------------------------------------------------------------------------- exact part
def lap_int(n, edges):
    L = [[0] * n for _ in range(n)]
    for u, v in edges:
        L[u][u] += 1
        L[v][v] += 1
        L[u][v] -= 1
        L[v][u] -= 1
    return L


def add_chord(L, u, v):
    L1 = [row[:] for row in L]
    L1[u][u] += 1
    L1[v][v] += 1
    L1[u][v] -= 1
    L1[v][u] -= 1
    return L1


def charpoly(L):
    n = len(L)
    return fmpz_mat(n, n, [x for row in L for x in row]).charpoly()


def sorted_real_roots(p):
    """Distinct real roots of a real-rooted integer polynomial as disjoint Arb balls."""
    rts = []
    for z, _m in p.complex_roots():
        if not z.imag.contains(0):
            raise ArithmeticError("non-real root of a symmetric-matrix charpoly")
        rts.append(z.real)
    rts.sort(key=lambda t: float(t.mid()))
    for i in range(len(rts) - 1):
        if not rts[i] < rts[i + 1]:
            raise ArithmeticError("root balls not separated; increase ctx.prec")
    return rts


class TreeData:
    """Exact data of L(T): charpoly, the factors carrying lambda_2 and lambda_n."""

    def __init__(self, n, edges):
        self.L = lap_int(n, edges)
        self.p0 = charpoly(self.L)
        _c, facs = self.p0.factor()
        roots = []
        for fi, (f, _e) in enumerate(facs):
            for z, _m in f.complex_roots():
                roots.append((z.real, fi))
        roots.sort(key=lambda t: float(t[0].mid()))
        for i in range(len(roots) - 1):
            if not roots[i][0] < roots[i + 1][0]:
                raise ArithmeticError("factor roots not separated")
        if not roots[0][0].contains(0):
            raise ArithmeticError("smallest root is not 0")
        self.l2_ball, f2i = roots[1]
        self.ln_ball, fni = roots[-1]
        self.f2 = facs[f2i][0]
        self.fn = facs[fni][0]


def rational_below(ball, eps):
    lo = float(ball.lower()) - eps
    q = fmpq(int(np.floor(lo * 2 ** 44)), 2 ** 44)
    if not arb(q) < ball:
        raise ArithmeticError("could not place a rational below the ball")
    return q


def roots_above(h, a):
    """Number of sign changes of h(x + a) (exact root count above a if h is real-rooted)."""
    P, Q = int(a.p), int(a.q)
    d = h.degree()
    xP = fmpz_poly([P, 1])
    H = fmpz_poly([0])
    powp = fmpz_poly([1])
    for i, ci in enumerate(h.coeffs()):
        if ci != 0:
            H += powp * (int(ci) * Q ** (d - i))
        powp = powp * xP
    coeffs = [int(x) for x in H.coeffs()]
    if coeffs[0] == 0:
        return None  # root exactly at a
    cs = [c for c in coeffs if c != 0]
    return sum(1 for i in range(len(cs) - 1) if (cs[i] > 0) != (cs[i + 1] > 0))


def arb_sign_dq(p0, p1):
    r0 = sorted_real_roots(p0)
    r1 = sorted_real_roots(p1)
    dq = r1[-1] / r1[1] - r0[-1] / r0[1]
    if dq > 0:
        return 1
    if dq < 0:
        return -1
    return None


def exact_sign(td, u, v):
    """Exact sign of dQ for chord {u, v}; returns (sign or None, method)."""
    p1 = charpoly(add_chord(td.L, u, v))
    l2_pinned = (p1 % td.f2).is_zero()
    if (p1 % td.fn).is_zero():
        h = p1
        while (h % td.fn).is_zero():
            h = h // td.fn
        ln_pinned = None
        for eps in (1e-9, 1e-13):
            a = rational_below(td.ln_ball, eps)
            if h.degree() <= 0 or roots_above(h, a) == 0:
                ln_pinned = True
                break
    else:
        ln_pinned = False
    if l2_pinned and ln_pinned is True:
        return 0, "exact_tie"
    if l2_pinned and ln_pinned is False:
        return 1, "exact_l2_pinned_ln_up"
    if (not l2_pinned) and ln_pinned is True:
        return -1, "exact_l2_up_ln_pinned"
    s = arb_sign_dq(td.p0, p1)
    return s, ("arb" if s is not None else "UNRESOLVED")


# ----------------------------------------------------------------------------- census
def census(n, tree_iter, band=1e-6, exact_all=False, sample=0, seed=1):
    t0 = time.time()
    iu, iv = np.triu_indices(n, 1)
    T = total = Be = 0
    B = 0
    by_d = {}
    methods = {"exact_tie": 0, "exact_l2_pinned_ln_up": 0, "exact_l2_up_ln_pinned": 0,
               "arb": 0, "UNRESOLVED": 0}
    band_count = 0
    band_pos = 0
    max_rel = 0.0
    min_pos_abs = None
    min_pos_rel = None
    rng = random.Random(seed)
    sample_pool = []
    for edges in tree_iter:
        T += 1
        L0 = np.zeros((n, n))
        for u, v in edges:
            L0[u, u] += 1
            L0[v, v] += 1
            L0[u, v] -= 1
            L0[v, u] -= 1
        ev0 = np.linalg.eigvalsh(L0)
        Q0 = ev0[-1] / ev0[1]
        D = all_distances(n, edges)
        mask = D[iu, iv] >= 2
        us, vs = iu[mask], iv[mask]
        m = len(us)
        total += m
        L1 = np.repeat(L0[None, :, :], m, axis=0)
        k = np.arange(m)
        L1[k, us, us] += 1
        L1[k, vs, vs] += 1
        L1[k, us, vs] -= 1
        L1[k, vs, us] -= 1
        ev1 = np.linalg.eigvalsh(L1)
        dQ = ev1[:, -1] / ev1[:, 1] - Q0
        rel = dQ / Q0
        ds = D[us, vs]
        td = None
        tree_has = False
        for j in range(m):
            d = int(ds[j])
            by_d.setdefault(d, [0, 0])
            by_d[d][1] += 1
            in_band = abs(rel[j]) <= band
            if exact_all or in_band:
                if td is None:
                    td = TreeData(n, edges)
                s, how = exact_sign(td, int(us[j]), int(vs[j]))
                methods[how] += 1
                if in_band:
                    band_count += 1
                if s is None:
                    continue
                if in_band and s == 1:
                    band_pos += 1
                if not in_band and s != (1 if rel[j] > 0 else -1):
                    raise AssertionError("float sign disagrees with exact sign outside band")
            else:
                s = 1 if rel[j] > 0 else -1
                if sample and rng.random() < 0.01 and len(sample_pool) < 50 * sample:
                    sample_pool.append((edges, int(us[j]), int(vs[j]), s))
            if s == 1:
                Be += 1
                tree_has = True
                by_d[d][0] += 1
                max_rel = max(max_rel, float(rel[j]))
                a = float(dQ[j])
                min_pos_abs = a if min_pos_abs is None else min(min_pos_abs, a)
                r = float(rel[j])
                min_pos_rel = r if min_pos_rel is None else min(min_pos_rel, r)
        B += tree_has
    sample_checked = sample_mismatch = 0
    if sample and sample_pool:
        for edges, u, v, s in rng.sample(sample_pool, min(sample, len(sample_pool))):
            p0 = charpoly(lap_int(n, edges))
            p1 = charpoly(add_chord(lap_int(n, edges), u, v))
            sample_checked += 1
            if arb_sign_dq(p0, p1) != s:
                sample_mismatch += 1
    return {
        "n": n, "T": T, "total_chords": total, "B": B, "I": T - B, "B_edges": Be,
        "max_rel_gain_pct": round(100 * max_rel, 4),
        "min_positive_dQ": min_pos_abs, "min_positive_rel_dQ": min_pos_rel,
        "by_distance": {d: by_d[d] for d in sorted(by_d)},
        "band": band, "exact_all": exact_all, "band_chords": band_count,
        "band_braess": band_pos, "exact_methods": methods,
        "sample_checked": sample_checked, "sample_mismatch": sample_mismatch,
        "elapsed_s": round(time.time() - t0, 1),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("n", type=int, nargs="+")
    ap.add_argument("--band", type=float, default=1e-6)
    ap.add_argument("--exact-all", action="store_true")
    ap.add_argument("--sample", type=int, default=0)
    ap.add_argument("--trees", default=None, help="sparse6 file (single n only)")
    ap.add_argument("--json", default=None)
    args = ap.parse_args()
    res = {}
    for n in args.n:
        it = trees_sparse6(args.trees) if args.trees else trees_networkx(n)
        r = census(n, it, band=args.band, exact_all=args.exact_all, sample=args.sample)
        res[n] = r
        print(json.dumps(r), flush=True)
        if r["exact_methods"]["UNRESOLVED"]:
            print("WARNING: unresolved chords at n =", n, file=sys.stderr)
    if args.json:
        with open(args.json, "w") as f:
            json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
