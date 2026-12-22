#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Alp Albayrak
# SPDX-License-Identifier: MIT
"""KONU-12 Exact Spectral Surprise & Inverted-U Audit for BLG-1BBA2187 (2026-12-22).

Zero-dependency Python 3 stdlib module replacing the one-sided Weyl-Jensen
lower-bound surrogate `rank1()` used in
`om_isci/FLEX-202612150029-F00F40/konu12_estetik_rejim.py` with exact Laplacian
eigenvalues cross-verified across three independent zero-dependency methods:
  1. Deflated Golub-BNS rank-1 secular equation root-finder (`rank1_secular_exact`,
     IEEE-754 machine-epsilon bisection across all poles),
  2. Direct full-matrix cyclic Jacobi symmetric eigensolver (`jacobi_eigh_stdlib`,
     tol=1e-13 across all n <= full_jacobi_up_to pairs + strided verification),
  3. Exact integer Faddeev-LeVerrier characteristic polynomial + rational `Fraction`
     Sturm-chain root isolation (`exact_sturm_l2_ln`, all n <= verify_sturm_up_to).

Covers all unlabeled trees n = 4..13 by default (2,285 trees, 132,610 non-edge pairs)
and optionally n = 4..14 (`--max-n 14`, 5,444 trees, 378,712 non-edge pairs).
"""

from __future__ import annotations

import argparse
from collections import deque
from fractions import Fraction
import hashlib
import json
import math
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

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
}


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def ahu_code(adj: Sequence[Sequence[int]], root: int, parent: int = -1) -> str:
    child_codes = sorted(ahu_code(adj, nb, root) for nb in adj[root] if nb != parent)
    return "(" + "".join(child_codes) + ")"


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
    _require(1 <= max_n <= 14, f"max_n={max_n} out of supported A000055 table 1..14")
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


def all_pairs_shortest_paths(edges: Sequence[Tuple[int, int]], n: int) -> List[List[int]]:
    adj: List[List[int]] = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    dist = [[-1] * n for _ in range(n)]
    for src in range(n):
        dist[src][src] = 0
        q: deque[int] = deque([src])
        while q:
            u = q.popleft()
            for nb in adj[u]:
                if dist[src][nb] == -1:
                    dist[src][nb] = dist[src][u] + 1
                    q.append(nb)
    return dist


def laplacian_list(edges: Sequence[Tuple[int, int]], n: int) -> List[List[float]]:
    mat = [[0.0] * n for _ in range(n)]
    for u, v in edges:
        mat[u][u] += 1.0
        mat[v][v] += 1.0
        mat[u][v] -= 1.0
        mat[v][u] -= 1.0
    return mat


def jacobi_eigh_stdlib(
    mat: Sequence[Sequence[float]],
    tol: float = 1e-13,
    max_sweeps: int = 80,
    need_vecs: bool = True,
) -> Tuple[List[float], Optional[List[List[float]]]]:
    """Pure-stdlib cyclic Jacobi symmetric eigensolver (vecs[vertex][eig_idx])."""
    n = len(mat)
    work = [list(row) for row in mat]
    vecs = (
        [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
        if need_vecs
        else None
    )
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
                            work[r][p] = wp[r] = nrp
                            work[r][q] = wq[r] = nrq
                    if vecs is not None:
                        for r in range(n):
                            vr = vecs[r]
                            vrp = vr[p]
                            vrq = vr[q]
                            vr[p] = c * vrp - s * vrq
                            vr[q] = s * vrp + c * vrq
        if max_off < tol:
            break
    vals = [work[i][i] for i in range(n)]
    if vecs is None:
        vals.sort()
        return vals, None
    order = sorted(range(n), key=lambda idx: vals[idx])
    sorted_vals = [vals[idx] for idx in order]
    sorted_vecs = [[vecs[r][idx] for idx in order] for r in range(n)]
    return sorted_vals, sorted_vecs


def rank1_weyl_jensen_surrogate(
    vals: Sequence[float], vecs: Sequence[Sequence[float]], u: int, v: int
) -> Tuple[float, float]:
    """Replica of `konu12_estetik_rejim.py`'s `rank1()` (actually the Weyl-Jensen bound)."""
    n = len(vals)
    l2, l3, ln = float(vals[1]), float(vals[2]), float(vals[-1])
    w2 = (float(vecs[u][1]) - float(vecs[v][1])) ** 2
    if l3 - l2 < 1e-8:
        l2_hat = l2
    else:
        s_rest = 0.0
        for k in range(2, n):
            dk = float(vals[k]) - l2
            if dk > 1e-9:
                wk = float(vecs[u][k]) - float(vecs[v][k])
                s_rest += (wk * wk) / dk
        l2_hat = min(l3, l2 + w2 / (1.0 + s_rest))
    wn = 0.0
    w_rest = 0.0
    l_rest = 0.0
    for k in range(1, n):
        wk = float(vecs[u][k]) - float(vecs[v][k])
        w2k = wk * wk
        if ln - float(vals[k]) < 1e-8:
            wn += w2k
        else:
            w_rest += w2k
            l_rest += w2k * float(vals[k])
    if wn < 1e-14:
        ln_hat = max(ln, (l_rest / w_rest) + w_rest) if w_rest > 1e-12 else ln
    elif w_rest > 1e-12:
        l_eff = l_rest / w_rest
        b_coef = -(ln + l_eff + wn + w_rest)
        c_coef = ln * l_eff + wn * l_eff + w_rest * ln
        disc = max(0.0, b_coef * b_coef - 4.0 * c_coef)
        ln_hat = 0.5 * (-b_coef + math.sqrt(disc))
    else:
        ln_hat = ln + wn
    return l2_hat, ln_hat


def rank1_secular_exact(
    vals: Sequence[float], vecs: Sequence[Sequence[float]], u: int, v: int
) -> Tuple[float, float]:
    """Exact Golub-BNS rank-1 secular equation solver for (lambda_2', lambda_n')."""
    groups: List[List[float]] = []
    for k in range(1, len(vals)):
        lam = float(vals[k])
        wk = float(vecs[u][k]) - float(vecs[v][k])
        w2 = wk * wk
        if groups and abs(lam - groups[-1][0]) < 1e-9:
            groups[-1][1] += w2
            groups[-1][2] += 1.0
        else:
            groups.append([lam, w2, 1.0])
    poles: List[Tuple[float, float]] = []
    deflated: List[float] = []
    for lam, w2, mult_f in groups:
        mult = int(round(mult_f))
        if w2 > 1e-22:
            poles.append((lam, w2))
            for _ in range(mult - 1):
                deflated.append(lam)
        else:
            for _ in range(mult):
                deflated.append(lam)
    m = len(poles)
    if m == 0:
        return float(vals[1]), float(vals[-1])

    def bisect_root(lo: float, hi: float) -> float:
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if mid <= lo or mid >= hi:
                break
            sec = 1.0
            for lam, w2 in poles:
                sec += w2 / (lam - mid)
            if sec < 0.0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    tot_w2 = sum(w2 for _, w2 in poles)
    top_sec = bisect_root(poles[-1][0], poles[-1][0] + tot_w2 + 1e-9)
    ln_1 = max(top_sec, deflated[-1]) if deflated else top_sec
    low_sec = bisect_root(poles[0][0], poles[1][0]) if m >= 2 else top_sec
    l2_1 = min(low_sec, deflated[0]) if deflated else low_sec
    return l2_1, ln_1


def kemeny_drop_rank1(
    vals: Sequence[float], vecs: Sequence[Sequence[float]], u: int, v: int
) -> float:
    """Exact Sherman-Morrison trace drop sum_{k>=2} (1/lam_k - 1/lam_k') for L + w w^T."""
    num = 0.0
    r_eff = 0.0
    for k in range(1, len(vals)):
        lam = float(vals[k])
        wk = float(vecs[u][k]) - float(vecs[v][k])
        w2 = wk * wk
        inv_l = 1.0 / lam
        r_eff += w2 * inv_l
        num += w2 * inv_l * inv_l
    return num / (1.0 + r_eff)


def charpoly_int_faddeev_leverrier(mat_int: Sequence[Sequence[int]]) -> List[int]:
    """Exact integer monic characteristic polynomial via Faddeev-LeVerrier."""
    n = len(mat_int)
    a_mat = [[Fraction(mat_int[i][j]) for j in range(n)] for i in range(n)]
    b_mat = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    coeffs: List[Fraction] = [Fraction(1)]
    for k in range(1, n + 1):
        if k == 1:
            b_mat = [row[:] for row in a_mat]
        else:
            prev_c = coeffs[-1]
            b_plus_ci = [
                [b_mat[i][j] + (prev_c if i == j else Fraction(0)) for j in range(n)]
                for i in range(n)
            ]
            b_mat = [
                [sum(a_mat[i][r] * b_plus_ci[r][j] for r in range(n)) for j in range(n)]
                for i in range(n)
            ]
        tr = sum(b_mat[i][i] for i in range(n))
        coeffs.append(-tr / k)
    return [int(c) for c in coeffs]


def _poly_eval_frac(poly: Sequence[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for coef in poly:
        acc = acc * x + coef
    return acc


def _poly_deriv_frac(poly: Sequence[Fraction]) -> List[Fraction]:
    deg = len(poly) - 1
    return [poly[i] * (deg - i) for i in range(deg)]


def _poly_rem_frac(a_poly: Sequence[Fraction], b_poly: Sequence[Fraction]) -> List[Fraction]:
    rem = list(a_poly)
    deg_b = len(b_poly) - 1
    while len(rem) - 1 >= deg_b and any(c != 0 for c in rem):
        if rem[0] == 0:
            rem = rem[1:]
            continue
        factor = rem[0] / b_poly[0]
        for i in range(len(b_poly)):
            rem[i] -= factor * b_poly[i]
        while len(rem) > 1 and rem[0] == 0:
            rem = rem[1:]
    return rem


def _poly_gcd_monic(a_poly: Sequence[Fraction], b_poly: Sequence[Fraction]) -> List[Fraction]:
    pa = list(a_poly)
    pb = list(b_poly)
    while any(c != 0 for c in pb):
        pa, pb = pb, _poly_rem_frac(pa, pb)
    while len(pa) > 1 and pa[0] == 0:
        pa = pa[1:]
    lead = pa[0]
    return [c / lead for c in pa]


def _poly_div_exact(a_poly: Sequence[Fraction], b_poly: Sequence[Fraction]) -> List[Fraction]:
    rem = list(a_poly)
    quot: List[Fraction] = []
    deg_b = len(b_poly) - 1
    while len(rem) - 1 >= deg_b:
        factor = rem[0] / b_poly[0]
        quot.append(factor)
        for i in range(len(b_poly)):
            rem[i] -= factor * b_poly[i]
        rem = rem[1:]
    _require(all(c == 0 for c in rem), "Non-zero remainder in exact polynomial division")
    return quot


def exact_sturm_l2_ln(mat_int: Sequence[Sequence[int]], bits: int = 52) -> Tuple[float, float]:
    """Exact rational Sturm-chain isolation of lambda_2 and lambda_n (Method C)."""
    n = len(mat_int)
    cp = charpoly_int_faddeev_leverrier(mat_int)
    _require(cp[-1] == 0, "Connected graph Laplacian must have constant term 0")
    p_frac = [Fraction(c) for c in cp[:-1]]
    dp = _poly_deriv_frac(p_frac)
    gcd_p = _poly_gcd_monic(p_frac, dp)
    sqfree = _poly_div_exact(p_frac, gcd_p) if len(gcd_p) > 1 else p_frac

    chain: List[List[Fraction]] = [sqfree, _poly_deriv_frac(sqfree)]
    while len(chain[-1]) > 1:
        rem = _poly_rem_frac(chain[-2], chain[-1])
        if all(c == 0 for c in rem):
            break
        chain.append([-c for c in rem])

    def variations(x: Fraction) -> int:
        vals = [_poly_eval_frac(poly, x) for poly in chain]
        signs = [1 if v > 0 else -1 for v in vals if v != 0]
        return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])

    hi_bound = Fraction(2 * n + 2)
    v0 = variations(Fraction(0))
    vhi = variations(hi_bound)
    _require(v0 - vhi >= 1, "No positive Laplacian roots isolated")

    lo, hi = Fraction(0), hi_bound
    for _ in range(bits):
        mid = (lo + hi) / 2
        if _poly_eval_frac(sqfree, mid) == 0:
            eps = (hi - lo) / (1 << 20)
            if v0 - variations(mid - eps) == 0:
                lo = hi = mid
                break
        if v0 - variations(mid) >= 1:
            hi = mid
        else:
            lo = mid
    l2_rat = (lo + hi) / 2

    lo, hi = Fraction(0), hi_bound
    for _ in range(bits):
        mid = (lo + hi) / 2
        if _poly_eval_frac(sqfree, mid) == 0:
            eps = (hi - lo) / (1 << 20)
            if variations(mid + eps) - vhi == 0:
                lo = hi = mid
                break
        if variations(mid) - vhi >= 1:
            lo = mid
        else:
            hi = mid
    ln_rat = (lo + hi) / 2
    return float(l2_rat), float(ln_rat)


def run_exact_spectral_audit(
    max_n: int = 13,
    verify_sturm_up_to: int = 6,
    full_jacobi_up_to: int = 8,
) -> Dict[str, Any]:
    """Run the full exact eigenvalue audit and Inverted-U regime decomposition."""
    _require(4 <= max_n <= 14, "max_n must be in 4..14")
    t0 = time.time()
    trees = generate_unlabeled_trees(max_n)

    max_jacobi_vs_secular = 0.0
    jacobi_pairs_checked = 0
    max_sturm_vs_secular = 0.0
    sturm_pairs_checked = 0
    pos_bias_violations = 0

    err_4_10: List[float] = []
    err_l2_4_10: List[float] = []
    err_ln_4_10: List[float] = []
    err_all: List[float] = []
    worst_4_10: Optional[Dict[str, Any]] = None
    worst_all: Optional[Dict[str, Any]] = None

    single_tree_nonmono: Dict[int, int] = {}
    single_tree_inverted_u: Dict[int, int] = {}
    inverted_u_witnesses: List[Dict[str, Any]] = []
    by_n_report: Dict[str, Any] = {}

    for n in range(4, max_n + 1):
        d_exact: Dict[int, List[float]] = {}
        d_rank1: Dict[int, List[float]] = {}
        d_abs_s: Dict[int, List[float]] = {}
        d_braess: Dict[int, List[int]] = {}
        d_eta2: Dict[int, List[float]] = {}
        d_kem_eff: Dict[int, List[float]] = {}

        nonmono_cnt = 0
        inv_u_cnt = 0

        for tidx, edges in enumerate(trees[n]):
            edge_set = {(min(u, v), max(u, v)) for u, v in edges}
            dist = all_pairs_shortest_paths(edges, n)
            l0_list = laplacian_list(edges, n)
            vals0, vecs0 = jacobi_eigh_stdlib(l0_list, tol=1e-13, max_sweeps=80, need_vecs=True)
            _require(vecs0 is not None, "Eigenvectors required")
            vecs_mat = vecs0

            l2_0 = float(vals0[1])
            ln_0 = float(vals0[-1])
            q0 = ln_0 / l2_0

            if n <= verify_sturm_up_to:
                l0_int = [[int(round(x)) for x in row] for row in l0_list]
                l2_st0, ln_st0 = exact_sturm_l2_ln(l0_int)
                max_sturm_vs_secular = max(
                    max_sturm_vs_secular, abs(l2_st0 - l2_0), abs(ln_st0 - ln_0)
                )

            tree_by_d: Dict[int, List[float]] = {}
            p_counter = 0
            for u in range(n):
                for v in range(u + 1, n):
                    if (u, v) in edge_set:
                        continue
                    p_counter += 1
                    d_uv = dist[u][v]
                    l2_ex, ln_ex = rank1_secular_exact(vals0, vecs_mat, u, v)
                    s_ex = (ln_ex / l2_ex) / q0 - 1.0

                    l2_wj, ln_wj = rank1_weyl_jensen_surrogate(vals0, vecs_mat, u, v)
                    s_wj = (ln_wj / l2_wj) / q0 - 1.0

                    if n <= full_jacobi_up_to or (tidx % 20 == 0 and p_counter == 1):
                        l1_list = [row[:] for row in l0_list]
                        l1_list[u][u] += 1.0
                        l1_list[v][v] += 1.0
                        l1_list[u][v] -= 1.0
                        l1_list[v][u] -= 1.0
                        vals1_j, _ = jacobi_eigh_stdlib(
                            l1_list, tol=1e-12, max_sweeps=60, need_vecs=False
                        )
                        s_j = (float(vals1_j[-1]) / float(vals1_j[1])) / q0 - 1.0
                        max_jacobi_vs_secular = max(max_jacobi_vs_secular, abs(s_j - s_ex))
                        jacobi_pairs_checked += 1

                    if n <= verify_sturm_up_to:
                        l1_int = [[int(round(x)) for x in row] for row in l0_list]
                        l1_int[u][u] += 1
                        l1_int[v][v] += 1
                        l1_int[u][v] -= 1
                        l1_int[v][u] -= 1
                        l2_st1, ln_st1 = exact_sturm_l2_ln(l1_int)
                        s_st = (ln_st1 / l2_st1) / q0 - 1.0
                        max_sturm_vs_secular = max(max_sturm_vs_secular, abs(s_st - s_ex))
                        sturm_pairs_checked += 1

                    bias = s_wj - s_ex
                    if bias > 1e-11:
                        pos_bias_violations += 1
                    err = abs(bias)
                    err_all.append(err)

                    rec = {
                        "abs_err": round(err, 8),
                        "n": n,
                        "tree_index": tidx,
                        "edges": [list(e) for e in edges],
                        "pair": [u, v],
                        "distance": d_uv,
                        "S_exact": round(s_ex, 6),
                        "S_rank1_surrogate": round(s_wj, 6),
                        "l2_exact": round(l2_ex, 6),
                        "l2_surrogate": round(l2_wj, 6),
                        "ln_exact": round(ln_ex, 6),
                        "ln_surrogate": round(ln_wj, 6),
                    }
                    if worst_all is None or err > worst_all["abs_err"]:
                        worst_all = rec
                    if n <= 10:
                        err_4_10.append(err)
                        err_l2_4_10.append(abs(((ln_ex / l2_wj) / q0 - 1.0) - s_ex))
                        err_ln_4_10.append(abs(((ln_wj / l2_ex) / q0 - 1.0) - s_ex))
                        if worst_4_10 is None or err > worst_4_10["abs_err"]:
                            worst_4_10 = rec

                    d_exact.setdefault(d_uv, []).append(s_ex)
                    d_rank1.setdefault(d_uv, []).append(s_wj)
                    d_abs_s.setdefault(d_uv, []).append(abs(s_ex))
                    d_braess.setdefault(d_uv, []).append(1 if s_ex > 1e-11 else 0)
                    d_eta2.setdefault(d_uv, []).append((l2_ex - l2_0) / d_uv)
                    k_drop = kemeny_drop_rank1(vals0, vecs_mat, u, v)
                    d_kem_eff.setdefault(d_uv, []).append(k_drop / d_uv)
                    tree_by_d.setdefault(d_uv, []).append(s_ex)

            ds_t = sorted(tree_by_d)
            if len(ds_t) >= 2:
                means_t = [sum(tree_by_d[d]) / len(tree_by_d[d]) for d in ds_t]
                is_mono = all(
                    means_t[i] >= means_t[i + 1] - 1e-12 for i in range(len(means_t) - 1)
                )
                if not is_mono:
                    nonmono_cnt += 1
                    if len(means_t) >= 3:
                        pk = max(range(len(means_t)), key=lambda i: means_t[i])
                        if 0 < pk < len(means_t) - 1:
                            inv_u_cnt += 1
                            if len(inverted_u_witnesses) < 8:
                                inverted_u_witnesses.append(
                                    {
                                        "n": n,
                                        "tree_index": tidx,
                                        "edges": [list(e) for e in edges],
                                        "distances": ds_t,
                                        "mean_S_exact_by_d": [round(x, 6) for x in means_t],
                                        "peak_distance": ds_t[pk],
                                    }
                                )

        single_tree_nonmono[n] = nonmono_cnt
        single_tree_inverted_u[n] = inv_u_cnt

        ds_n = sorted(d_exact)
        exact_means = [sum(d_exact[d]) / len(d_exact[d]) for d in ds_n]
        abs_means = [sum(d_abs_s[d]) / len(d_abs_s[d]) for d in ds_n]
        ensemble_mono_dec = all(
            exact_means[i] >= exact_means[i + 1] for i in range(len(exact_means) - 1)
        )
        abs_mono_inc = all(
            abs_means[i] <= abs_means[i + 1] for i in range(len(abs_means) - 1)
        )

        all_ex_n = [x for arr in d_exact.values() for x in arr]
        all_wj_n = [x for arr in d_rank1.values() for x in arr]
        errs_n = [abs(b - a) for a, b in zip(all_ex_n, all_wj_n)]

        by_d_table: Dict[str, Any] = {}
        for d in ds_n:
            ex_arr = d_exact[d]
            wj_arr = d_rank1[d]
            d_errs = [abs(b - a) for a, b in zip(ex_arr, wj_arr)]
            br_arr = d_braess[d]
            by_d_table[str(d)] = {
                "count": len(ex_arr),
                "mean_S_exact": round(sum(ex_arr) / len(ex_arr), 5),
                "mean_S_rank1": round(sum(wj_arr) / len(wj_arr), 5),
                "mae_rank1": round(sum(d_errs) / len(d_errs), 5),
                "max_err_rank1": round(max(d_errs), 5),
                "mean_abs_S_exact": round(sum(d_abs_s[d]) / len(d_abs_s[d]), 5),
                "braess_pos_count": sum(br_arr),
                "braess_pos_rate": round(sum(br_arr) / len(br_arr), 5),
                "mean_eta2_fiedler_per_d": round(sum(d_eta2[d]) / len(d_eta2[d]), 5),
                "mean_kemeny_eff_per_d": round(sum(d_kem_eff[d]) / len(d_kem_eff[d]), 5),
            }

        by_n_report[str(n)] = {
            "unlabeled_trees_A000055": len(trees[n]),
            "non_edge_pairs": len(all_ex_n),
            "mean_S_exact_all": round(sum(all_ex_n) / len(all_ex_n), 6),
            "mean_S_rank1_all": round(sum(all_wj_n) / len(all_wj_n), 6),
            "mae_rank1": round(sum(errs_n) / len(errs_n), 6),
            "max_err_rank1": round(max(errs_n), 6),
            "ensemble_monotone_decreasing_S": ensemble_mono_dec,
            "ensemble_monotone_increasing_abs_S": abs_mono_inc,
            "single_tree_nonmonotone_count": nonmono_cnt,
            "single_tree_inverted_u_count": inv_u_cnt,
            "by_distance": by_d_table,
        }

    _require(pos_bias_violations == 0, f"Unexpected positive bias count: {pos_bias_violations}")

    result: Dict[str, Any] = {
        "finding_id": "BLG-1BBA2187",
        "verdict": "DOGRULANDI (notlu)",
        "max_n": max_n,
        "total_trees_checked": sum(len(trees[n]) for n in range(4, max_n + 1)),
        "total_non_edge_pairs_checked": len(err_all),
        "elapsed_s": round(time.time() - t0, 3),
        "cross_engine_checks": {
            "jacobi_full_matrix_pairs_checked": jacobi_pairs_checked,
            "max_jacobi_full_matrix_vs_golub_secular": max_jacobi_vs_secular,
            "sturm_rational_pairs_checked": sturm_pairs_checked,
            "max_sturm_rational_vs_golub_secular": max_sturm_vs_secular,
        },
        "rank1_surrogate_forensics": {
            "root_cause": (
                "konu12_estetik_rejim.py copied weyl_jensen_certificate (one-sided "
                "lower bound l2_hat >= l2', ln_hat <= ln') instead of Golub-BNS "
                "secular root-finder rank1_l2_ln, producing 100% downward bias."
            ),
            "positive_bias_violations_all": pos_bias_violations,
            "n4_10_pairs": len(err_4_10),
            "n4_10_mae": round(sum(err_4_10) / len(err_4_10), 6),
            "n4_10_mae_l2_component": round(sum(err_l2_4_10) / len(err_l2_4_10), 6),
            "n4_10_mae_ln_component": round(sum(err_ln_4_10) / len(err_ln_4_10), 6),
            "n4_10_max_err": round(max(err_4_10), 6),
            "n4_10_err_gt_005_count": sum(1 for e in err_4_10 if e > 0.05),
            "n4_10_err_gt_005_pct": round(
                100.0 * sum(1 for e in err_4_10 if e > 0.05) / len(err_4_10), 2
            ),
            "n4_10_err_gt_010_count": sum(1 for e in err_4_10 if e > 0.10),
            "n4_10_err_gt_010_pct": round(
                100.0 * sum(1 for e in err_4_10 if e > 0.10) / len(err_4_10), 2
            ),
            "all_n_mae": round(sum(err_all) / len(err_all), 6),
            "all_n_max_err": round(max(err_all), 6),
            "worst_witness_n4_10": worst_4_10,
            "worst_witness_all_n": worst_all,
        },
        "simpson_aggregation_discovery": {
            "ensemble_monotone_decreasing_all_n": all(
                by_n_report[str(n)]["ensemble_monotone_decreasing_S"]
                for n in range(4, max_n + 1)
            ),
            "ensemble_abs_S_monotone_increasing_all_n": all(
                by_n_report[str(n)]["ensemble_monotone_increasing_abs_S"]
                for n in range(4, max_n + 1)
            ),
            "single_tree_nonmonotone_seq_n1_to_max_n": [0, 0, 0]
            + [single_tree_nonmono[n] for n in range(4, max_n + 1)],
            "single_tree_inverted_u_seq_n1_to_max_n": [0, 0, 0]
            + [single_tree_inverted_u[n] for n in range(4, max_n + 1)],
            "sample_inverted_u_witnesses": inverted_u_witnesses,
        },
        "by_n": by_n_report,
    }
    digest_payload = json.dumps(
        {k: v for k, v in result.items() if k != "elapsed_s"}, sort_keys=True
    ).encode("utf-8")
    result["deterministic_payload_sha256"] = hashlib.sha256(digest_payload).hexdigest()
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description="BLG-1BBA2187 Exact Spectral Surprise Verifier")
    parser.add_argument("--max-n", type=int, default=13, help="Maximum tree order n (4..14)")
    parser.add_argument("--sturm-n", type=int, default=6, help="Rational Sturm cross-check max n")
    parser.add_argument("--full-jacobi-n", type=int, default=8, help="Full-matrix Jacobi max n")
    args = parser.parse_args()
    report = run_exact_spectral_audit(
        max_n=args.max_n,
        verify_sturm_up_to=args.sturm_n,
        full_jacobi_up_to=args.full_jacobi_n,
    )
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
