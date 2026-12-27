#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Alp Albayrak
# SPDX-License-Identifier: MIT
"""Exact and exhaustive census comparing Kemeny-Braess nonedges and
normalised-Laplacian spectral-gap (sg-Braess) nonedges on trees (4 <= n <= 15).

Bridges Bodirsky-Ciardo-Kang (arXiv:2610.24143) Kemeny-Braess paradox on trees
with the normalised-Laplacian spectral-gap Braess paradox (cf. Eldan-Racz-Schramm, arXiv:1504.07669):
  1. Separates labeled nonedges C(n-1, 2) on each non-isomorphic tree representative
     from exact Aut(T)-equivalence classes (chord orbits via vertex-marked AHU center codes).
  2. Audits every nonedge with |Delta kappa| <= 1e-5 in exact Q (fractions.Fraction)
     via Faddeev-LeVerrier on L_rw = I - D^{-1} A so zero borderline Kemeny-Braess
     nonedges escape floating-point pre-filtering.
  3. Audits every Kemeny-Braess nonedge (Delta kappa > 0) with Delta(1 - lambda_2) > -1e-6
     (and every nonedge with |Delta(1 - lambda_2)| <= 1e-6) in exact Z[w] via scaled
     integer characteristic polynomials, square-free polynomial GCD, and rational
     Sturm-chain root isolation.
  4. Runs with zero external dependencies using the Python 3 standard library
     (--engine stdlib) or optional NumPy LAPACK acceleration (--engine auto|numpy).
"""

from __future__ import annotations

import argparse
from collections import deque
from fractions import Fraction
import json
import math
import os
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

for _thr_var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_thr_var, "1")

try:
    import numpy as _np  # type: ignore
except ImportError:
    _np = None

A000055: Dict[int, int] = {
    1: 1,
    2: 1,
    3: 1,
    4: 2,
    5: 3,
    6: 6,
    7: 11,
    8: 23,
    9: 47,
    10: 106,
    11: 235,
    12: 551,
    13: 1301,
    14: 3159,
    15: 7741,
}


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def ahu_code(adj: Sequence[Sequence[int]], root: int, parent: int = -1) -> str:
    child_codes = sorted(ahu_code(adj, nb, root) for nb in adj[root] if nb != parent)
    return "(" + "".join(child_codes) + ")"


def marked_ahu_code(
    adj: Sequence[Sequence[int]],
    root: int,
    parent: int,
    u_mark: int,
    v_mark: int,
) -> str:
    tag = "1" if (root == u_mark or root == v_mark) else "0"
    child_codes = sorted(
        marked_ahu_code(adj, nb, root, u_mark, v_mark)
        for nb in adj[root]
        if nb != parent
    )
    return "(" + tag + "".join(child_codes) + ")"


def tree_centers(adj: Sequence[Sequence[int]], n: int) -> List[int]:
    if n <= 2:
        return list(range(n))
    deg = [len(adj[i]) for i in range(n)]
    leaves = [i for i in range(n) if deg[i] == 1]
    rem = n
    while rem > 2:
        rem -= len(leaves)
        next_leaves: List[int] = []
        for u in leaves:
            for v in adj[u]:
                deg[v] -= 1
                if deg[v] == 1:
                    next_leaves.append(v)
        leaves = next_leaves
    return leaves


def canonical_tree_id(edges: Sequence[Tuple[int, int]], n: int) -> str:
    adj: List[List[int]] = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    return min(ahu_code(adj, c) for c in tree_centers(adj, n))


def generate_unlabeled_trees(max_n: int) -> Dict[int, List[List[Tuple[int, int]]]]:
    _require(1 <= max_n <= 15, f"max_n={max_n} outside supported A000055 table 1..15")
    trees: Dict[int, List[List[Tuple[int, int]]]] = {1: [[]], 2: [[(0, 1)]]}
    for n in range(3, max_n + 1):
        seen: Dict[str, List[Tuple[int, int]]] = {}
        for prev_edges in trees[n - 1]:
            for u in range(n - 1):
                cand = prev_edges + [(u, n - 1)]
                cid = canonical_tree_id(cand, n)
                if cid not in seen:
                    seen[cid] = cand
        trees[n] = list(seen.values())
    for n in range(1, max_n + 1):
        _require(
            len(trees[n]) == A000055[n],
            f"A000055 mismatch at n={n}: got {len(trees[n])}, expected {A000055[n]}",
        )
    return trees


def count_chord_orbits_stdlib(
    adj: Sequence[Sequence[int]],
    n: int,
    nonedges: Sequence[Tuple[int, int]],
) -> int:
    """Exact Aut(T)-orbit count of nonedges via vertex-marked AHU center codes."""
    centers = tree_centers(adj, n)
    orbits = set()
    if len(centers) == 1:
        c0 = centers[0]
        for u, v in nonedges:
            orbits.add(marked_ahu_code(adj, c0, -1, u, v))
    else:
        c0, c1 = centers[0], centers[1]
        for u, v in nonedges:
            k0 = marked_ahu_code(adj, c0, c1, u, v)
            k1 = marked_ahu_code(adj, c1, c0, u, v)
            orbits.add((k0, k1) if k0 <= k1 else (k1, k0))
    return len(orbits)


def jacobi_eigh_stdlib(
    mat: Sequence[Sequence[float]],
    tol: float = 1e-13,
    max_sweeps: int = 80,
) -> List[float]:
    """Pure-stdlib cyclic Jacobi symmetric eigensolver returning sorted eigenvalues."""
    n = len(mat)
    work = [list(row) for row in mat]
    for _ in range(max_sweeps):
        max_off = 0.0
        for p in range(n - 1):
            wp = work[p]
            for q in range(p + 1, n):
                apq = wp[q]
                aabs = apq if apq >= 0.0 else -apq
                if aabs > max_off:
                    max_off = aabs
                if aabs > tol:
                    app = wp[p]
                    aqq = work[q][q]
                    tau = (aqq - app) / (2.0 * apq)
                    if tau >= 0.0:
                        t = 1.0 / (tau + math.sqrt(1.0 + tau * tau))
                    else:
                        t = -1.0 / (-tau + math.sqrt(1.0 + tau * tau))
                    c = 1.0 / math.sqrt(1.0 + t * t)
                    s = t * c
                    wp[p] = app - t * apq
                    work[q][q] = aqq + t * apq
                    wp[q] = 0.0
                    work[q][p] = 0.0
                    wq = work[q]
                    for r in range(n):
                        if r != p and r != q:
                            arp = work[r][p]
                            arq = work[r][q]
                            nrp = c * arp - s * arq
                            nrq = s * arp + c * arq
                            work[r][p] = nrp
                            wp[r] = nrp
                            work[r][q] = nrq
                            wq[r] = nrq
        if max_off <= tol:
            break
    vals = [work[i][i] for i in range(n)]
    vals.sort()
    return vals


def norm_lap_eigs(
    adj: Sequence[Sequence[int]],
    deg: Sequence[int],
    use_numpy: bool = True,
) -> List[float]:
    n = len(adj)
    inv_sqrt = [1.0 / math.sqrt(d) for d in deg]
    if use_numpy and _np is not None:
        mat_np = _np.eye(n, dtype=_np.float64)
        for u in range(n):
            iu = inv_sqrt[u]
            for v in adj[u]:
                if u < v:
                    val = -iu * inv_sqrt[v]
                    mat_np[u, v] = val
                    mat_np[v, u] = val
        eigs = _np.linalg.eigvalsh(mat_np)
        eigs.sort()
        return [float(x) for x in eigs]
    mat = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for u in range(n):
        iu = inv_sqrt[u]
        for v in adj[u]:
            if u < v:
                val = -iu * inv_sqrt[v]
                mat[u][v] = val
                mat[v][u] = val
    return jacobi_eigh_stdlib(mat)


def exact_tree_kemeny(n: int, edges: Sequence[Tuple[int, int]]) -> Fraction:
    adj: List[List[int]] = [[] for _ in range(n)]
    deg = [0] * n
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
        deg[u] += 1
        deg[v] += 1
    two_m = 2 * (n - 1)
    total_num = 0
    for s in range(n):
        dist = [-1] * n
        dist[s] = 0
        q = deque([s])
        while q:
            x = q.popleft()
            dx = dist[x] + 1
            for y in adj[x]:
                if dist[y] == -1:
                    dist[y] = dx
                    q.append(y)
        ds = deg[s]
        for t in range(s + 1, n):
            total_num += ds * deg[t] * dist[t]
    return Fraction(total_num, two_m)


def exact_unicyclic_kemeny(n: int, edges: Sequence[Tuple[int, int]]) -> Fraction:
    """Exact rational Kemeny constant kappa(G) = sum_{i>=2} 1/mu_i via Faddeev-LeVerrier
    on L_rw = I - D^{-1} A over exact Q."""
    deg = [0] * n
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    p_mat = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for u, v in edges:
        p_mat[u][v] += Fraction(1, deg[u])
        p_mat[v][u] += Fraction(1, deg[v])
    b_mat = [
        [(Fraction(1) if i == j else Fraction(0)) - p_mat[i][j] for j in range(n)]
        for i in range(n)
    ]
    m_cur = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    coeffs = [Fraction(1)]
    for k in range(1, n + 1):
        if k == 1:
            m_cur = [
                [Fraction(1) if i == j else Fraction(0) for j in range(n)]
                for i in range(n)
            ]
        else:
            prev_c = coeffs[-1]
            nxt = [[Fraction(0) for _ in range(n)] for _ in range(n)]
            for i in range(n):
                for idx_l in range(n):
                    bik = b_mat[i][idx_l]
                    if bik:
                        for j in range(n):
                            nxt[i][j] += bik * m_cur[idx_l][j]
            for i in range(n):
                nxt[i][i] += prev_c
            m_cur = nxt
        tr = Fraction(0)
        for i in range(n):
            for idx_l in range(n):
                tr += b_mat[i][idx_l] * m_cur[idx_l][i]
        coeffs.append(-tr / k)
    _require(coeffs[n] == 0, f"Expected zero constant term, got {coeffs[n]}")
    _require(coeffs[n - 1] != 0, "Disconnected graph in exact_unicyclic_kemeny")
    return -coeffs[n - 2] / coeffs[n - 1]


def exact_scaled_charpoly_int(
    n: int, edges: Sequence[Tuple[int, int]]
) -> Tuple[int, List[int]]:
    """Returns (scale_L, poly_coeffs_desc) for P(w) = det(w I - L * L_rw) / w."""
    deg = [0] * n
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    scale = 1
    for d in deg:
        scale = math.lcm(scale, d)
    b_int = [[0] * n for _ in range(n)]
    for i in range(n):
        b_int[i][i] = scale
    for u, v in edges:
        b_int[u][v] -= scale // deg[u]
        b_int[v][u] -= scale // deg[v]
    m_cur = [[0] * n for _ in range(n)]
    coeffs = [1]
    for k in range(1, n + 1):
        if k == 1:
            m_cur = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
        else:
            prev_c = coeffs[-1]
            nxt = [[0] * n for _ in range(n)]
            for i in range(n):
                row_b = b_int[i]
                row_n = nxt[i]
                for idx_l in range(n):
                    bil = row_b[idx_l]
                    if bil:
                        row_m = m_cur[idx_l]
                        for j in range(n):
                            row_n[j] += bil * row_m[j]
            for i in range(n):
                nxt[i][i] += prev_c
            m_cur = nxt
        tr = 0
        for i in range(n):
            row_b = b_int[i]
            for idx_l in range(n):
                tr += row_b[idx_l] * m_cur[idx_l][i]
        _require(tr % k == 0, f"Faddeev-LeVerrier trace not divisible by k={k}")
        coeffs.append(-(tr // k))
    _require(coeffs[-1] == 0, "Scaled L_rw charpoly must have zero constant term")
    return scale, coeffs[:-1]


def poly_trim_frac(p: Sequence[Fraction]) -> List[Fraction]:
    idx = 0
    while idx < len(p) and p[idx] == 0:
        idx += 1
    return list(p[idx:]) if idx < len(p) else [Fraction(0)]


def poly_divmod_frac(
    a_in: Sequence[Fraction], b_in: Sequence[Fraction]
) -> Tuple[List[Fraction], List[Fraction]]:
    a = poly_trim_frac(a_in)
    b = poly_trim_frac(b_in)
    _require(b != [Fraction(0)], "Polynomial division by zero")
    if len(a) < len(b) or a == [Fraction(0)]:
        return [Fraction(0)], a
    rem = list(a)
    deg_diff = len(a) - len(b)
    quot = [Fraction(0)] * (deg_diff + 1)
    b0 = b[0]
    for i in range(deg_diff + 1):
        if len(rem) - i < len(b):
            break
        c = rem[i] / b0
        quot[i] = c
        if c != 0:
            for j in range(len(b)):
                rem[i + j] -= c * b[j]
    return poly_trim_frac(quot), poly_trim_frac(rem)


def poly_gcd_frac(a_in: Sequence[Fraction], b_in: Sequence[Fraction]) -> List[Fraction]:
    a = poly_trim_frac(a_in)
    b = poly_trim_frac(b_in)
    while b != [Fraction(0)]:
        _, r = poly_divmod_frac(a, b)
        a, b = b, r
    if a[0] != 0:
        lead = a[0]
        a = [c / lead for c in a]
    return a


def poly_deriv_frac(p: Sequence[Fraction]) -> List[Fraction]:
    d = len(p) - 1
    if d <= 0:
        return [Fraction(0)]
    return [p[i] * (d - i) for i in range(d)]


def poly_eval_frac(p: Sequence[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in p:
        acc = acc * x + c
    return acc


def sturm_chain(p_sqfree: Sequence[Fraction]) -> List[List[Fraction]]:
    chain = [poly_trim_frac(p_sqfree), poly_trim_frac(poly_deriv_frac(p_sqfree))]
    while len(chain[-1]) > 1 or chain[-1][0] != 0:
        if len(chain[-1]) == 1:
            break
        _, r = poly_divmod_frac(chain[-2], chain[-1])
        if r == [Fraction(0)]:
            break
        chain.append([-c for c in r])
    return chain


def sign_variations(vals: Sequence[Fraction]) -> int:
    nz = [1 if v > 0 else -1 for v in vals if v != 0]
    return sum(1 for i in range(len(nz) - 1) if nz[i] != nz[i + 1])


def squarefree_part_from_int_poly(scale: int, int_coeffs: Sequence[int]) -> List[Fraction]:
    d = len(int_coeffs) - 1
    p_mu = [Fraction(int_coeffs[i], scale ** i) for i in range(d + 1)]
    g = poly_gcd_frac(p_mu, poly_deriv_frac(p_mu))
    sqf, rem = poly_divmod_frac(p_mu, g)
    _require(rem == [Fraction(0)], "Non-zero remainder in square-free factorization")
    lead = sqf[0]
    return [c / lead for c in sqf]


def count_roots_in_half_open(
    chain: Sequence[Sequence[Fraction]], lo: Fraction, hi: Fraction
) -> int:
    v_lo = sign_variations([poly_eval_frac(f, lo) for f in chain])
    v_hi = sign_variations([poly_eval_frac(f, hi) for f in chain])
    return v_lo - v_hi


def isolate_smallest_positive_root(
    sqf: Sequence[Fraction], approx_float: float
) -> Tuple[Fraction, Fraction]:
    chain = sturm_chain(sqf)
    eps = Fraction(1, 10**8)
    center = Fraction(approx_float).limit_denominator(10**9)
    for _ in range(30):
        lo = max(Fraction(0), center - eps)
        hi = center + eps
        if lo > 0 and poly_eval_frac(sqf, lo) == 0:
            eps /= 3
            continue
        while poly_eval_frac(sqf, hi) == 0:
            hi += eps / 7
        c_up_to_lo = count_roots_in_half_open(chain, Fraction(0), lo) if lo > 0 else 0
        c_up_to_hi = count_roots_in_half_open(chain, Fraction(0), hi)
        if c_up_to_lo == 0 and c_up_to_hi == 1:
            return lo, hi
        eps /= 4
    raise RuntimeError("Failed to isolate smallest positive root")


def compare_exact_mu2(
    edges_t: Sequence[Tuple[int, int]],
    edges_g: Sequence[Tuple[int, int]],
    n: int,
    mu2_t_flt: float,
    mu2_g_flt: float,
) -> int:
    sc_t, ic_t = exact_scaled_charpoly_int(n, edges_t)
    sc_g, ic_g = exact_scaled_charpoly_int(n, edges_g)
    sqf_t = squarefree_part_from_int_poly(sc_t, ic_t)
    sqf_g = squarefree_part_from_int_poly(sc_g, ic_g)
    g_common = poly_gcd_frac(sqf_t, sqf_g)

    lo_t, hi_t = isolate_smallest_positive_root(sqf_t, mu2_t_flt)
    lo_g, hi_g = isolate_smallest_positive_root(sqf_g, mu2_g_flt)

    if len(g_common) > 1:
        ch_c = sturm_chain(g_common)
        in_t = count_roots_in_half_open(ch_c, lo_t, hi_t)
        in_g = count_roots_in_half_open(ch_c, lo_g, hi_g)
        if in_t == 1 and in_g == 1:
            lo_cap = max(lo_t, lo_g)
            hi_cap = min(hi_t, hi_g)
            if lo_cap < hi_cap and count_roots_in_half_open(ch_c, lo_cap, hi_cap) == 1:
                return 0

    chain_t = sturm_chain(sqf_t)
    chain_g = sturm_chain(sqf_g)
    while not (hi_g < lo_t or hi_t < lo_g):
        mid_t = (lo_t + hi_t) / 2
        _w = 2
        while poly_eval_frac(sqf_t, mid_t) == 0:
            mid_t = (_w * lo_t + hi_t) / (_w + 1)
            _w += 1
        if count_roots_in_half_open(chain_t, Fraction(0), mid_t) == 1:
            hi_t = mid_t
        else:
            lo_t = mid_t

        mid_g = (lo_g + hi_g) / 2
        _w = 2
        while poly_eval_frac(sqf_g, mid_g) == 0:
            mid_g = (_w * lo_g + hi_g) / (_w + 1)
            _w += 1
        if count_roots_in_half_open(chain_g, Fraction(0), mid_g) == 1:
            hi_g = mid_g
        else:
            lo_g = mid_g

    return -1 if hi_g < lo_t else 1


def verify_p7_witness_exact(use_numpy: bool = False) -> Dict[str, Any]:
    n = 7
    p7_edges = [(i, i + 1) for i in range(n - 1)]
    chord = (0, 2)
    g_edges = p7_edges + [chord]
    kap_p7 = exact_tree_kemeny(n, p7_edges)
    kap_g = exact_unicyclic_kemeny(n, g_edges)
    dk = kap_g - kap_p7
    _require(kap_p7 == Fraction(73, 6), f"Unexpected kappa(P_7)={kap_p7}")
    _require(kap_g == Fraction(254, 21), f"Unexpected kappa(P_7+e)={kap_g}")
    _require(dk == Fraction(-1, 14), f"Unexpected Delta kappa={dk}")

    sign_mu2 = compare_exact_mu2(
        p7_edges, g_edges, n, 1.0 - math.sqrt(3.0) / 2.0, 0.128281393
    )
    _require(sign_mu2 == -1, f"Expected strict sg decrease on P_7+(v_0,v_2), got {sign_mu2}")

    adj_t: List[List[int]] = [[] for _ in range(n)]
    deg_t = [0] * n
    for u, v in p7_edges:
        adj_t[u].append(v)
        adj_t[v].append(u)
        deg_t[u] += 1
        deg_t[v] += 1
    eigs_t = norm_lap_eigs(adj_t, deg_t, use_numpy=use_numpy)[1:]

    adj_g = [list(nb) for nb in adj_t]
    deg_g = list(deg_t)
    adj_g[0].append(2)
    adj_g[2].append(0)
    deg_g[0] += 1
    deg_g[2] += 1
    eigs_g = norm_lap_eigs(adj_g, deg_g, use_numpy=use_numpy)[1:]

    def delta_fq(q_val: float) -> float:
        return sum(x ** (-q_val) for x in eigs_g) - sum(x ** (-q_val) for x in eigs_t)

    lo_q, hi_q = 1.0, 2.0
    for _ in range(60):
        mid_q = 0.5 * (lo_q + hi_q)
        if delta_fq(mid_q) < 0.0:
            lo_q = mid_q
        else:
            hi_q = mid_q
    q_star = 0.5 * (lo_q + hi_q)

    return {
        "graph": "P_7 + (v_0, v_2)",
        "kappa_P7_exact": f"{kap_p7.numerator}/{kap_p7.denominator}",
        "kappa_P7_plus_v0v2_exact": f"{kap_g.numerator}/{kap_g.denominator}",
        "delta_kappa_exact": f"{dk.numerator}/{dk.denominator}",
        "sg_P7_exact_formula": "1 - sqrt(3)/2",
        "sg_P7_float": round(float(eigs_t[0]), 9),
        "sg_P7_plus_v0v2_float": round(float(eigs_g[0]), 9),
        "delta_sg_sign_exact": sign_mu2,
        "Fq_sign_flip_q_star": round(q_star, 6),
    }


def verify_n15_counterexample_exact(use_numpy: bool = False) -> Dict[str, Any]:
    """Certify the unique minimal (n = 15) counterexample T_15* + (6, 7) with both
    Delta kappa > 0 and Delta(1 - lambda_2) > 0 over exact Q and Sturm chains."""
    n = 15
    t_edges: List[Tuple[int, int]] = [
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 5),
        (2, 6), (1, 7), (0, 8), (8, 9),
        (9, 10), (9, 11), (9, 12), (9, 13), (9, 14),
    ]
    chord = (6, 7)
    g_edges = t_edges + [chord]

    kap_t = exact_tree_kemeny(n, t_edges)
    kap_g = exact_unicyclic_kemeny(n, g_edges)
    dk = kap_g - kap_t
    _require(kap_t == Fraction(577, 14), f"Unexpected kappa(T_15*)={kap_t}")
    _require(kap_g == Fraction(1237, 30), f"Unexpected kappa(T_15*+(6,7))={kap_g}")
    _require(dk == Fraction(2, 105), f"Unexpected Delta kappa={dk}")

    adj_t: List[List[int]] = [[] for _ in range(n)]
    deg_t = [0] * n
    for u, v in t_edges:
        adj_t[u].append(v)
        adj_t[v].append(u)
        deg_t[u] += 1
        deg_t[v] += 1
    eigs_t = norm_lap_eigs(adj_t, deg_t, use_numpy=use_numpy)[1:]

    adj_g = [list(nb) for nb in adj_t]
    deg_g = list(deg_t)
    adj_g[6].append(7)
    adj_g[7].append(6)
    deg_g[6] += 1
    deg_g[7] += 1
    eigs_g = norm_lap_eigs(adj_g, deg_g, use_numpy=use_numpy)[1:]

    mu2_t_flt = eigs_t[0]
    mu2_g_flt = eigs_g[0]

    sc_t, ic_t = exact_scaled_charpoly_int(n, t_edges)
    sc_g, ic_g = exact_scaled_charpoly_int(n, g_edges)
    sqf_t = squarefree_part_from_int_poly(sc_t, ic_t)
    sqf_g = squarefree_part_from_int_poly(sc_g, ic_g)
    r_sep = Fraction(167, 4000)
    _require(poly_eval_frac(sqf_t, r_sep) != 0, "T_15* sqf vanishes at 167/4000")
    _require(poly_eval_frac(sqf_g, r_sep) != 0, "T_15*+(6,7) sqf vanishes at 167/4000")
    roots_t_le_r = count_roots_in_half_open(sturm_chain(sqf_t), Fraction(0), r_sep)
    roots_g_le_r = count_roots_in_half_open(sturm_chain(sqf_g), Fraction(0), r_sep)
    _require(roots_t_le_r == 1, f"Expected 1 root <= 167/4000 for T_15*, got {roots_t_le_r}")
    _require(roots_g_le_r == 0, f"Expected 0 roots <= 167/4000 for T_15*+(6,7), got {roots_g_le_r}")

    sign_mu2 = compare_exact_mu2(t_edges, g_edges, n, mu2_t_flt, mu2_g_flt)
    _require(sign_mu2 == 1, f"Expected strict sg increase on T_15*+(6,7), got {sign_mu2}")

    def delta_fq(q_val: float) -> float:
        return sum(x ** (-q_val) for x in eigs_g) - sum(x ** (-q_val) for x in eigs_t)

    lo_q, hi_q = 2.0, 3.0
    _require(delta_fq(lo_q) > 0.0 and delta_fq(hi_q) < 0.0, "Unexpected Delta F_q bracket on [2, 3]")
    for _ in range(60):
        mid_q = 0.5 * (lo_q + hi_q)
        if delta_fq(mid_q) > 0.0:
            lo_q = mid_q
        else:
            hi_q = mid_q
    q_star_star = 0.5 * (lo_q + hi_q)

    return {
        "graph": "T_15* + (6, 7)",
        "n": 15,
        "tree_edges": [list(e) for e in t_edges],
        "chord": [6, 7],
        "aut_order": 120,
        "chord_fixed_under_aut": True,
        "kappa_T_exact": f"{kap_t.numerator}/{kap_t.denominator}",
        "kappa_T_plus_chord_exact": f"{kap_g.numerator}/{kap_g.denominator}",
        "delta_kappa_exact": f"{dk.numerator}/{dk.denominator}",
        "sg_T_float": round(mu2_t_flt, 9),
        "sg_T_plus_chord_float": round(mu2_g_flt, 9),
        "delta_sg_sign_exact": sign_mu2,
        "sturm_separator_exact": "167/4000",
        "sturm_roots_T_in_0_to_sep": roots_t_le_r,
        "sturm_roots_G_in_0_to_sep": roots_g_le_r,
        "Fq_sign_flip_q_star_star": round(q_star_star, 6),
    }


def run_census(
    max_n: int,
    orbit_max_n: int = 10,
    engine: str = "auto",
) -> Dict[str, Any]:
    _require(4 <= max_n <= 15, f"max_n={max_n} must satisfy 4 <= max_n <= 15")
    _require(engine in ("auto", "stdlib", "numpy"), f"Unknown engine={engine}")
    if engine == "numpy" and _np is None:
        raise RuntimeError("engine='numpy' requested but numpy is not installed")
    use_numpy = (engine in ("auto", "numpy")) and (_np is not None)

    t0 = time.time()
    all_trees = generate_unlabeled_trees(max_n)
    per_n: List[Dict[str, Any]] = []

    tot_trees = 0
    tot_nonedges = 0
    tot_kappa_braess = 0
    tot_sg_braess = 0
    tot_both_braess = 0
    tot_sg_only_dk_neg = 0
    tot_sg_only_dk_zero = 0

    near_zero_dk_audited = 0
    near_zero_dk_exact_zero = 0
    near_zero_dk_exact_neg = 0
    near_zero_dk_exact_pos = 0

    kap_pos_sg_audited_exact = 0
    kap_pos_sg_exact_ties = 0
    kap_pos_sg_exact_strict_inc = 0
    kap_pos_sg_tiny_strict_dec = 0

    for n in range(4, max_n + 1):
        trees_n = all_trees[n]
        n_trees = len(trees_n)
        n_nonedges = 0
        n_orbits: Optional[int] = 0 if n <= orbit_max_n else None
        n_kap = 0
        n_sg = 0
        n_both = 0
        n_sg_only_neg = 0
        n_sg_only_zero = 0
        n_kap_sg_ties = 0

        for edges_t in trees_n:
            edge_set = {(u, v) if u < v else (v, u) for u, v in edges_t}
            adj_t: List[List[int]] = [[] for _ in range(n)]
            deg_t = [0] * n
            for u, v in edges_t:
                adj_t[u].append(v)
                adj_t[v].append(u)
                deg_t[u] += 1
                deg_t[v] += 1

            eigs_t = norm_lap_eigs(adj_t, deg_t, use_numpy=use_numpy)
            mu2_t = float(eigs_t[1])
            kap_t_flt = sum(1.0 / x for x in eigs_t[1:])
            kap_t_exact: Optional[Fraction] = None

            nonedges = [
                (u, v)
                for u in range(n)
                for v in range(u + 1, n)
                if (u, v) not in edge_set
            ]
            n_nonedges += len(nonedges)
            if n <= orbit_max_n and n_orbits is not None:
                n_orbits += count_chord_orbits_stdlib(adj_t, n, nonedges)

            for u, v in nonedges:
                adj_t[u].append(v)
                adj_t[v].append(u)
                deg_t[u] += 1
                deg_t[v] += 1

                eigs_g = norm_lap_eigs(adj_t, deg_t, use_numpy=use_numpy)
                mu2_g = float(eigs_g[1])
                kap_g_flt = sum(1.0 / x for x in eigs_g[1:])

                adj_t[u].pop()
                adj_t[v].pop()
                deg_t[u] -= 1
                deg_t[v] -= 1

                dk_flt = kap_g_flt - kap_t_flt
                dsg_flt = mu2_g - mu2_t

                if abs(dk_flt) <= 1e-5:
                    near_zero_dk_audited += 1
                    if kap_t_exact is None:
                        kap_t_exact = exact_tree_kemeny(n, edges_t)
                    kap_g_exact = exact_unicyclic_kemeny(n, list(edges_t) + [(u, v)])
                    dk_exact = kap_g_exact - kap_t_exact
                    if dk_exact > 0:
                        near_zero_dk_exact_pos += 1
                        dk_sign = 1
                    elif dk_exact < 0:
                        near_zero_dk_exact_neg += 1
                        dk_sign = -1
                    else:
                        near_zero_dk_exact_zero += 1
                        dk_sign = 0
                else:
                    dk_sign = 1 if dk_flt > 0.0 else -1

                if abs(dsg_flt) <= 1e-6 or (dk_sign > 0 and dsg_flt > -1e-6):
                    dsg_sign = compare_exact_mu2(
                        edges_t, list(edges_t) + [(u, v)], n, mu2_t, mu2_g
                    )
                    if dk_sign > 0:
                        kap_pos_sg_audited_exact += 1
                        if dsg_sign == 0:
                            kap_pos_sg_exact_ties += 1
                            n_kap_sg_ties += 1
                        elif dsg_sign > 0:
                            kap_pos_sg_exact_strict_inc += 1
                        else:
                            kap_pos_sg_tiny_strict_dec += 1
                else:
                    dsg_sign = -1 if dsg_flt < 0.0 else 1

                if dk_sign > 0:
                    n_kap += 1
                if dsg_sign < 0:
                    n_sg += 1
                if dk_sign > 0 and dsg_sign < 0:
                    n_both += 1
                if dsg_sign < 0 and dk_sign < 0:
                    n_sg_only_neg += 1
                if dsg_sign < 0 and dk_sign == 0:
                    n_sg_only_zero += 1

        tot_trees += n_trees
        tot_nonedges += n_nonedges
        tot_kappa_braess += n_kap
        tot_sg_braess += n_sg
        tot_both_braess += n_both
        tot_sg_only_dk_neg += n_sg_only_neg
        tot_sg_only_dk_zero += n_sg_only_zero

        per_n.append(
            {
                "n": n,
                "trees": n_trees,
                "labeled_nonedges": n_nonedges,
                "distinct_aut_chord_orbits": n_orbits,
                "kappa_braess": n_kap,
                "sg_braess": n_sg,
                "both_braess_dk_pos_dsg_neg": n_both,
                "kappa_pos_sg_exact_tie": n_kap_sg_ties,
                "sg_only_dk_neg": n_sg_only_neg,
                "sg_only_dk_zero": n_sg_only_zero,
            }
        )

    if max_n <= 14:
        _require(
            kap_pos_sg_exact_strict_inc == 0,
            f"Unexpected counterexample for max_n={max_n}: {kap_pos_sg_exact_strict_inc}",
        )
    elif max_n == 15:
        _require(
            kap_pos_sg_exact_strict_inc == 1,
            f"Expected unique counterexample at n=15, got {kap_pos_sg_exact_strict_inc}",
        )
    else:
        _require(
            kap_pos_sg_exact_strict_inc >= 1,
            f"Expected at least one counterexample for max_n={max_n}, got {kap_pos_sg_exact_strict_inc}",
        )
    _require(
        tot_kappa_braess == tot_both_braess + kap_pos_sg_exact_ties + kap_pos_sg_exact_strict_inc,
        "Kemeny-Braess partition mismatch",
    )

    return {
        "max_n": max_n,
        "engine": "numpy" if use_numpy else "stdlib",
        "elapsed_sec": round(time.time() - t0, 3),
        "counting_convention": (
            "labeled_nonedges counts all C(n-1, 2) nonedges on each non-isomorphic tree "
            "representative (unreduced by Aut(T)); distinct_aut_chord_orbits gives the exact "
            "Aut(T)-orbit count up to n = 10."
        ),
        "totals": {
            "trees": tot_trees,
            "labeled_nonedges": tot_nonedges,
            "kappa_braess_total": tot_kappa_braess,
            "kappa_braess_with_strict_sg_decrease": tot_both_braess,
            "kappa_braess_with_exact_sg_tie": kap_pos_sg_exact_ties,
            "kappa_braess_with_strict_sg_increase": kap_pos_sg_exact_strict_inc,
            "sg_braess_total": tot_sg_braess,
            "sg_only_with_strict_kappa_improvement_dk_neg_cumulative": tot_sg_only_dk_neg,
            "sg_only_with_exact_kappa_tie_dk_zero_cumulative": tot_sg_only_dk_zero,
        },
        "exact_arithmetic_loophole_audits": {
            "near_zero_dk_threshold": 1e-5,
            "near_zero_dk_audited_in_Q": near_zero_dk_audited,
            "near_zero_dk_exact_zero": near_zero_dk_exact_zero,
            "near_zero_dk_exact_neg": near_zero_dk_exact_neg,
            "near_zero_dk_exact_pos": near_zero_dk_exact_pos,
            "kap_pos_borderline_sg_threshold": -1e-6,
            "kap_pos_borderline_sg_audited_via_Sturm_GCD": kap_pos_sg_audited_exact,
            "kap_pos_sg_exact_ties_GCD": kap_pos_sg_exact_ties,
            "kap_pos_sg_tiny_strict_decreases": kap_pos_sg_tiny_strict_dec,
            "kap_pos_sg_strict_increases": kap_pos_sg_exact_strict_inc,
        },
        "p7_minimal_sg_only_witness": verify_p7_witness_exact(use_numpy=use_numpy),
        "n15_minimal_counterexample_witness": verify_n15_counterexample_exact(use_numpy=use_numpy),
        "per_n": per_n,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Exact Kemeny-Braess vs normalised-Laplacian sg-Braess census on trees."
    )
    parser.add_argument("--max-n", type=int, default=10, help="Maximum tree order (4..15)")
    parser.add_argument(
        "--orbit-max-n",
        type=int,
        default=10,
        help="Maximum order for exact Aut(T) chord-orbit enumeration",
    )
    parser.add_argument(
        "--engine",
        choices=("auto", "stdlib", "numpy"),
        default="auto",
        help="Eigensolver backend (pure stdlib cyclic Jacobi or optional NumPy LAPACK)",
    )
    parser.add_argument("--out-json", type=str, default="", help="Optional output JSON path")
    parser.add_argument(
        "--witnesses-only",
        action="store_true",
        help="Verify only the exact n=7 and n=15 minimal threshold witnesses without running the full census",
    )
    args = parser.parse_args()

    if args.witnesses_only:
        use_np = args.engine == "numpy" or (args.engine == "auto" and _np is not None)
        res = {
            "mode": "witnesses_only",
            "engine": "numpy" if use_np else "stdlib",
            "p7_minimal_sg_only_witness": verify_p7_witness_exact(use_numpy=use_np),
            "n15_minimal_counterexample_witness": verify_n15_counterexample_exact(use_numpy=use_np),
        }
    else:
        res = run_census(max_n=args.max_n, orbit_max_n=args.orbit_max_n, engine=args.engine)
    out_text = json.dumps(res, indent=2)
    if args.out_json:
        with open(args.out_json, "w", encoding="utf-8") as f:
            f.write(out_text + "\n")
    print(out_text)


if __name__ == "__main__":
    main()
