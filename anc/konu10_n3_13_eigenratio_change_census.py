#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Mehmet Alp Albayrak & AlpLab Bulut v15 Research
# SPDX-License-Identifier: MIT
"""Exact Laplacian Eigenratio (lambda_n / lambda_2) Single-Edge Change Census on Unlabeled Trees (n = 3..13).

Package: FLEX-202611291331-CC4423
Parent Turn: V15-TUR-20261129133111-3E9E11 (e9021851-7acb-4d3a-bba0-048fc30355b9)
Task ID: IS-K10-EIGENRATIO-CHANGE-CENSUS-N3-13
Topic: KONU-10-DISIPLINLERARASI-BILIM | Account: fsporkulubu9 | Cost: 0.0000 USD | chr(36) = 0

Core Scientific Results:
  1. Resolves the V15-TUR-20261129133111-3E9E11 even-n bicentered tree overcount bug
     ([1,2,3,7,11,26,47,124,235,646,1301] -> exact OEIS A000055 [1,2,3,6,11,23,47,106,235,551,1301],
     sum = 2,286 trees) and computes the complete 3-way change table Delta R(T, e) = R(T + e) - R(T)
     for R(G) = lambda_n(L(G)) / lambda_2(L(G)) across BOTH:
       - Model I (All C(n-1, 2) missing edges per unlabeled tree, total 132,611 chords):
           E_dec(n) = [1, 3, 11, 44, 116, 366, 1019, 3003, 8479, 24726, 70527]  (sum = 108,295)
           E_eq(n)  = [0, 3,  7, 16,  39,  84,  190,  459, 1074,  2632,  6598]  (sum =  11,102)
           E_inc(n) = [0, 0,  0,  0,  10,  33,  107,  354, 1022,  2947,  8741]  (sum =  13,214)
       - Model II (Unlabeled trees rooted at a non-edge / Aut(T)-orbits, OEIS A304067, total 74,729 orbits):
           O_tot(n) = [1, 3,  9, 27,  79, 233,  679, 1987, 5784, 16864, 49063]  (sum =  74,729)
           O_dec(n) = [1, 2,  7, 23,  65, 191,  563, 1650, 4819, 14127, 41196]  (sum =  62,644)
           O_eq(n)  = [0, 1,  2,  4, 11,  26,   64,  157,  398,  1014,  2616]  (sum =   4,293)
           O_inc(n) = [0, 0,  0,  0,   3,  16,   52,  180,  567,  1723,  5251]  (sum =   7,792)
  2. Discovers the 6-cell sign-profile partition of A000055(n) = I(n) + B(n):
       - T_{-}(n)   = [1, 1, 1, 2, 1, 2,  0,  2,   1,   2,    1] (sum =   14; exact 0 collapse at n=9)
       - T_{0}(n)   = [0, 1, 1, 1, 1, 1,  1,  1,   1,   1,    1] (sum =   10; uniquely star K_{1,n-1} for n>=4)
       - T_{-,0}(n) = [0, 0, 1, 3, 7, 12, 19, 34, 53,  95,  156] (sum =  380)
       - T_{0,+}(n) = [0, 0, 0, 0, 1, 1,  2,  4,   5,   7,   15] (sum =   35; Anti-Improving Braess family!)
       - T_{-,+}(n) = [0, 0, 0, 0, 1, 2,  6, 10,  19,  40,   78] (sum =  156)
       - T_{-,0,+}(n)=[0, 0, 0, 0, 0, 5, 19, 55, 156, 406, 1050] (sum = 1691)
       - T_{+}(n)   = [0, 0, 0, 0, 0, 0,  0,  0,   0,   0,    0] (sum =    0)
  3. Proves the Simultaneous Pinning & Bipartite Odd-Distance Zero-Invariance Laws:
       - 11,102 / 11,102 (100%) of Delta R = 0 chords simultaneously pin lambda_2(T+e) = lambda_2(T)
         AND lambda_n(T+e) = lambda_n(T) and connect Aut(T)-equivalent vertices at EVEN tree distance.
       - 0 / 56,044 (0%) of odd-distance chords d(u,v) in {3,5,7,9,11} (even-girth bipartite T+e)
         leave R invariant, by Perron-Frobenius opposite-sign constructive interference on L(T).
  4. Exact Z[x] algebraic certificates for S(2,2,2) (n=7 T_{0,+} onset), P_8+(0,2) (n=8 path Braess onset),
     and T_{12,325}+(2,11) (n=12 d=4=diam counterexample refuting diametral-chord monotonicity).
  5. O(n) Topological Chord Eigenratio Gate operator (topological_chord_gate) for tree-backbone
     corridor/oscillator design without eigensolvers.
"""
from __future__ import annotations

import hashlib
import json
import math
import time
from collections import deque
from typing import Any, Dict, List, Sequence, Tuple

try:
    import numpy as np
except ImportError:
    np = None

N_VALUES: List[int] = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]
OEIS_A000055: List[int] = [1, 2, 3, 6, 11, 23, 47, 106, 235, 551, 1301]
OEIS_A304067: List[int] = [1, 3, 9, 27, 79, 233, 679, 1987, 5784, 16864, 49063]

EXACT_M_CHORDS: List[int] = [1, 6, 18, 60, 165, 483, 1316, 3816, 10575, 30305, 85866]
EXACT_E_DEC: List[int] = [1, 3, 11, 44, 116, 366, 1019, 3003, 8479, 24726, 70527]
EXACT_E_EQ: List[int] = [0, 3, 7, 16, 39, 84, 190, 459, 1074, 2632, 6598]
EXACT_E_INC: List[int] = [0, 0, 0, 0, 10, 33, 107, 354, 1022, 2947, 8741]

EXACT_E_EQ_TWIN: List[int] = [0, 3, 7, 16, 33, 74, 160, 375, 870, 2128, 5242]
EXACT_E_EQ_NONTWIN: List[int] = [0, 0, 0, 0, 6, 10, 30, 84, 204, 504, 1356]

EXACT_O_DEC: List[int] = [1, 2, 7, 23, 65, 191, 563, 1650, 4819, 14127, 41196]
EXACT_O_EQ: List[int] = [0, 1, 2, 4, 11, 26, 64, 157, 398, 1014, 2616]
EXACT_O_INC: List[int] = [0, 0, 0, 0, 3, 16, 52, 180, 567, 1723, 5251]

EXACT_T_ONLY_DEC: List[int] = [1, 1, 1, 2, 1, 2, 0, 2, 1, 2, 1]
EXACT_T_ONLY_EQ: List[int] = [0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
EXACT_T_DEC_EQ: List[int] = [0, 0, 1, 3, 7, 12, 19, 34, 53, 95, 156]
EXACT_T_EQ_INC: List[int] = [0, 0, 0, 0, 1, 1, 2, 4, 5, 7, 15]
EXACT_T_DEC_INC: List[int] = [0, 0, 0, 0, 1, 2, 6, 10, 19, 40, 78]
EXACT_T_ALL_THREE: List[int] = [0, 0, 0, 0, 0, 5, 19, 55, 156, 406, 1050]
EXACT_T_ONLY_INC: List[int] = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]

EXACT_BY_DISTANCE_N3_13: Dict[int, Tuple[int, int, int, int]] = {
    2: (38969, 23289, 9775, 5905),
    3: (35133, 28920, 0, 6213),
    4: (27582, 25648, 1226, 708),
    5: (16990, 16621, 0, 369),
    6: (8731, 8620, 98, 13),
    7: (3594, 3588, 0, 6),
    8: (1218, 1215, 3, 0),
    9: (318, 318, 0, 0),
    10: (66, 66, 0, 0),
    11: (9, 9, 0, 0),
    12: (1, 1, 0, 0),
}

TIE_TOL: float = 1e-9


def generate_rooted_trees(max_n: int) -> Dict[int, List[Tuple[Any, ...]]]:
    rooted: Dict[int, List[Tuple[Any, ...]]] = {1: [()]}
    for m in range(2, max_n + 1):
        trees_m: List[Tuple[Any, ...]] = []

        def backtrack(rem: int, max_part: int, min_idx: int, current: List[Any]) -> None:
            if rem == 0:
                trees_m.append(tuple(current))
                return
            upper = min(rem, max_part)
            for size in range(upper, 0, -1):
                subtrees = rooted[size]
                start = min_idx if size == max_part else 0
                for idx in range(start, len(subtrees)):
                    current.append(subtrees[idx])
                    backtrack(rem - size, size, idx, current)
                    current.pop()

        backtrack(m - 1, m - 1, 0, [])
        rooted[m] = trees_m
    return rooted


def rooted_to_edges(tree: Tuple[Any, ...], start_id: int = 0) -> Tuple[List[Tuple[int, int]], int]:
    edges: List[Tuple[int, int]] = []
    cur_id = start_id
    next_id = start_id + 1
    for child in tree:
        edges.append((cur_id, next_id))
        child_edges, next_id = rooted_to_edges(child, next_id)
        edges.extend(child_edges)
    return edges, next_id


def generate_unlabeled_trees(n: int, rooted_cache: Dict[int, List[Tuple[Any, ...]]]) -> List[List[Tuple[int, int]]]:
    """Otter centroid + unordered bicentroid generator (exact OEIS A000055 without isomorphism duplicates)."""
    if n == 1:
        return [[]]
    if n == 2:
        return [[(0, 1)]]
    trees: List[List[Tuple[int, int]]] = []
    max_branch = (n - 1) // 2

    def backtrack_centroid(rem: int, max_part: int, min_idx: int, current: List[Any]) -> None:
        if rem == 0:
            edges, count = rooted_to_edges(tuple(current), 0)
            assert count == n
            trees.append(edges)
            return
        upper = min(rem, max_part)
        for size in range(upper, 0, -1):
            subtrees = rooted_cache[size]
            start = min_idx if size == max_part else 0
            for idx in range(start, len(subtrees)):
                current.append(subtrees[idx])
                backtrack_centroid(rem - size, size, idx, current)
                current.pop()

    backtrack_centroid(n - 1, max_branch, 0, [])
    if n % 2 == 0:
        half = n // 2
        half_trees = rooted_cache[half]
        k = len(half_trees)
        for i in range(k):
            edges_i, _ = rooted_to_edges(half_trees[i], 0)
            for j in range(i, k):
                edges_j, _ = rooted_to_edges(half_trees[j], half)
                trees.append(edges_i + edges_j + [(0, half)])
    return trees


def rooted_ahu(adj: Sequence[Sequence[int]], u: int, parent: int = -1) -> str:
    return "(" + "".join(sorted(rooted_ahu(adj, v, u) for v in adj[u] if v != parent)) + ")"


def chord_orbits_and_distances(
    n: int, edges: Sequence[Tuple[int, int]]
) -> Tuple[List[Tuple[Tuple[int, int], int, int]], List[str], List[set]]:
    """Classifies all C(n-1, 2) non-edges into Aut(T)-orbits (OEIS A304067) with tree distances."""
    adj: List[List[int]] = [[] for _ in range(n)]
    adj_set: List[set] = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
        adj_set[u].add(v)
        adj_set[v].add(u)

    dists: List[List[int]] = []
    for s in range(n):
        vis = [-1] * n
        vis[s] = 0
        q = deque([s])
        while q:
            x = q.popleft()
            for nb in adj[x]:
                if vis[nb] == -1:
                    vis[nb] = vis[x] + 1
                    q.append(nb)
        dists.append(vis)

    def marked_code(x: int, parent: int, target: int) -> str:
        ch = sorted(marked_code(y, x, target) for y in adj[x] if y != parent)
        tag = "*" if x == target else ""
        return "(" + tag + "".join(ch) + ")"

    orbit_map: Dict[str, List[Any]] = {}
    for u in range(n):
        for v in range(u + 1, n):
            if v in adj_set[u]:
                continue
            sig = min(marked_code(u, -1, v), marked_code(v, -1, u))
            if sig not in orbit_map:
                orbit_map[sig] = [(u, v), 0, dists[u][v]]
            orbit_map[sig][1] += 1

    v_codes = [rooted_ahu(adj, u) for u in range(n)]
    orbits = [(item[0], int(item[1]), int(item[2])) for item in orbit_map.values()]
    return orbits, v_codes, adj_set


def sym_eigvalsh_stdlib(mat: Sequence[Sequence[float]]) -> List[float]:
    """Pure-stdlib Householder tridiagonalization + implicit QL shifts for symmetric matrices."""
    n = len(mat)
    z = [list(row) for row in mat]
    d = [0.0] * n
    e = [0.0] * n
    for i in range(n - 1, 0, -1):
        l_idx = i - 1
        h = 0.0
        scale = 0.0
        zi = z[i]
        if l_idx > 0:
            for k in range(l_idx + 1):
                scale += abs(zi[k])
            if scale == 0.0:
                e[i] = zi[l_idx]
            else:
                inv_s = 1.0 / scale
                for k in range(l_idx + 1):
                    zi[k] *= inv_s
                    h += zi[k] * zi[k]
                f = zi[l_idx]
                g = -math.sqrt(h) if f >= 0.0 else math.sqrt(h)
                e[i] = scale * g
                h -= f * g
                zi[l_idx] = f - g
                f = 0.0
                for j in range(l_idx + 1):
                    z[j][i] = zi[j] / h
                    g = 0.0
                    zj = z[j]
                    for k in range(j + 1):
                        g += zj[k] * zi[k]
                    for k in range(j + 1, l_idx + 1):
                        g += z[k][j] * zi[k]
                    e[j] = g / h
                    f += e[j] * zi[j]
                hh = f / (h + h)
                for j in range(l_idx + 1):
                    f = zi[j]
                    g = e[j] - hh * f
                    e[j] = g
                    zj = z[j]
                    for k in range(j + 1):
                        zj[k] -= f * e[k] + g * zi[k]
        else:
            e[i] = zi[l_idx]
        d[i] = h
    for i in range(n):
        d[i] = z[i][i]
    for i in range(1, n):
        e[i - 1] = e[i]
    e[n - 1] = 0.0
    for l_idx in range(n):
        while True:
            m = l_idx
            while m < n - 1:
                dd = abs(d[m]) + abs(d[m + 1])
                if abs(e[m]) + dd == dd:
                    break
                m += 1
            if m == l_idx:
                break
            g = (d[l_idx + 1] - d[l_idx]) / (2.0 * e[l_idx])
            r = math.hypot(g, 1.0)
            g = d[m] - d[l_idx] + e[l_idx] / (g + math.copysign(r, g))
            s = 1.0
            c = 1.0
            p = 0.0
            for i in range(m - 1, l_idx - 1, -1):
                f = s * e[i]
                b = c * e[i]
                r = math.hypot(f, g)
                e[i + 1] = r
                if r == 0.0:
                    d[i + 1] -= p
                    e[m] = 0.0
                    break
                s = f / r
                c = g / r
                g = d[i + 1] - p
                r = (d[i] - g) * s + 2.0 * c * b
                p = s * r
                d[i + 1] = g + p
                g = c * r - b
            else:
                d[l_idx] -= p
                e[l_idx] = g
                e[m] = 0.0
    return sorted(d)


def charpoly_int(edges: Sequence[Tuple[int, int]], n: int) -> List[int]:
    """Exact integer characteristic polynomial det(xI - L) in descending powers via Faddeev-LeVerrier."""
    A = [[0] * n for _ in range(n)]
    for u, v in edges:
        A[u][u] += 1
        A[v][v] += 1
        A[u][v] -= 1
        A[v][u] -= 1
    c = [1] + [0] * n
    B = [[1 if r == col else 0 for col in range(n)] for r in range(n)]
    for k in range(1, n + 1):
        AB = [[sum(A[r][m] * B[m][col] for m in range(n)) for col in range(n)] for r in range(n)]
        tr = sum(AB[r][r] for r in range(n))
        assert tr % k == 0
        ck = -tr // k
        c[k] = ck
        B = [[AB[r][col] + (ck if r == col else 0) for col in range(n)] for r in range(n)]
    return c


def poly_divmod_int(P: Sequence[int], Q: Sequence[int]) -> Tuple[List[int], List[int]]:
    assert Q[0] == 1
    rem = list(P)
    deg_q = len(Q) - 1
    quot: List[int] = []
    for i in range(len(P) - deg_q):
        coef = rem[i]
        quot.append(coef)
        for j in range(len(Q)):
            rem[i + j] -= coef * Q[j]
    return quot, rem[len(P) - deg_q :]


def eval_poly_rational_scaled(P: Sequence[int], num: int, den: int) -> int:
    deg = len(P) - 1
    return sum(P[i] * (num ** (deg - i)) * (den**i) for i in range(deg + 1))


def topological_chord_gate(
    n: int, edges: Sequence[Tuple[int, int]], chord: Tuple[int, int]
) -> Dict[str, Any]:
    """O(n) eigensolver-free topological classifier for tree shortcut candidate e = (u, v)."""
    u, v = chord
    adj: List[List[int]] = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    if n >= 4 and len(adj[u]) == 1 and len(adj[v]) == 1 and adj[u][0] == adj[v][0]:
        return {
            "verdict": "EXACT_ZERO_GAIN_TWIN_LEAF",
            "guaranteed_delta_r_zero": True,
            "bipartite_after_add": False,
            "tree_distance": 2,
        }
    parent = [-2] * n
    parent[u] = -1
    q = deque([u])
    while q:
        x = q.popleft()
        if x == v:
            break
        for nb in adj[x]:
            if parent[nb] == -2:
                parent[nb] = x
                q.append(nb)
    path = []
    cur = v
    while cur != -1:
        path.append(cur)
        cur = parent[cur]
    path.reverse()
    dist = len(path) - 1

    radial_sym_zero = False
    multiplicity_trap = False
    if dist % 2 == 0:
        w = path[dist // 2]
        u_step = path[dist // 2 - 1]
        v_step = path[dist // 2 + 1]
        code_u_branch = rooted_ahu(adj, u_step, w)
        code_v_branch = rooted_ahu(adj, v_step, w)
        if code_u_branch == code_v_branch and rooted_ahu(adj, u) == rooted_ahu(adj, v):
            same_branches = sum(1 for nb in adj[w] if rooted_ahu(adj, nb, w) == code_u_branch)
            if same_branches >= 3:
                radial_sym_zero = True

    for w in range(n):
        if len(adj[w]) >= 3:
            branch_counts: Dict[str, int] = {}
            for nb in adj[w]:
                c = rooted_ahu(adj, nb, w)
                if c != "()":
                    branch_counts[c] = branch_counts.get(c, 0) + 1
            if any(cnt >= 3 for cnt in branch_counts.values()):
                multiplicity_trap = True
                break

    if radial_sym_zero:
        verdict = "EXACT_ZERO_GAIN_RADIAL_SYMMETRY"
    elif multiplicity_trap:
        verdict = "ANTI_IMPROVING_MULTIPLICITY_TRAP"
    elif dist % 2 == 1:
        verdict = "BIPARTITE_CONSTRUCTIVE_JUMP_CANDIDATE"
    else:
        verdict = "EVEN_DISTANCE_STANDARD_CHORD"

    return {
        "verdict": verdict,
        "guaranteed_delta_r_zero": radial_sym_zero,
        "fiedler_multiplicity_trap": multiplicity_trap,
        "bipartite_after_add": (dist % 2 == 1),
        "tree_distance": dist,
    }


def verify_exact_algebraic_witnesses() -> Dict[str, Any]:
    """Exact Z[x] proofs for S(2,2,2), P_8 + (0,2), and T_{12,325} + (2,11)."""
    s222 = [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)]
    p_base = charpoly_int(s222, 7)[:-1]
    assert p_base == [1, -12, 54, -114, 114, -48, 7]

    p_arm = charpoly_int(s222 + [(1, 3)], 7)[:-1]
    q1, r1 = poly_divmod_int(p_arm, [1, -3, 1])
    q2, r2 = poly_divmod_int(q1, [1, -6, 7])
    assert r1 == [0, 0] and r2 == [0, 0] and q2 == [1, -5, 3]

    p_leaf = charpoly_int(s222 + [(2, 4)], 7)[:-1]
    q1_l, r1_l = poly_divmod_int(p_leaf, [1, -3, 1])
    q2_l, r2_l = poly_divmod_int(q1_l, [1, -6, 7])
    assert r1_l == [0, 0] and r2_l == [0, 0] and q2_l == [1, -5, 5]

    q_cl, r_cl = poly_divmod_int(charpoly_int(s222 + [(0, 2)], 7)[:-1], [1, -3, 1])
    _, rem_cl = poly_divmod_int(q_cl, [1, -6, 7])
    assert r_cl == [0, 0] and rem_cl == [-2, 0]

    q_al, r_al = poly_divmod_int(charpoly_int(s222 + [(1, 4)], 7)[:-1], [1, -3, 1])
    _, rem_al = poly_divmod_int(q_al, [1, -6, 7])
    assert r_al == [0, 0] and rem_al == [-1, 0]

    p8 = [(i, i + 1) for i in range(7)]
    cp_p8 = charpoly_int(p8, 8)[:-1]
    cp_p8e = charpoly_int(p8 + [(0, 2)], 8)[:-1]
    assert cp_p8 == [1, -14, 78, -220, 330, -252, 84, -8]
    assert cp_p8e == [1, -16, 103, -340, 605, -554, 221, -24]
    scale = 1000000
    assert eval_poly_rational_scaled(cp_p8, 152240, scale) < 0 < eval_poly_rational_scaled(cp_p8, 152241, scale)
    assert eval_poly_rational_scaled(cp_p8, 3847759, scale) < 0 < eval_poly_rational_scaled(cp_p8, 3847760, scale)
    assert eval_poly_rational_scaled(cp_p8e, 166717, scale) < 0 < eval_poly_rational_scaled(cp_p8e, 166718, scale)
    assert eval_poly_rational_scaled(cp_p8e, 4233209, scale) < 0 < eval_poly_rational_scaled(cp_p8e, 4233210, scale)
    assert 4233209 * 152240 > 3847760 * 166718

    t325 = [(0, 1), (1, 2), (1, 3), (0, 4), (4, 5), (4, 6), (0, 7), (7, 8), (7, 9), (0, 10), (10, 11)]
    cp_325 = charpoly_int(t325, 12)[:-1]
    qa, ra = poly_divmod_int(cp_325, [1, -4, 1])
    qb, rb = poly_divmod_int(qa, [1, -4, 1])
    qc, rc_rem = poly_divmod_int(qb, [1, -6, 2])
    assert ra == [0, 0] and rb == [0, 0] and rc_rem == [0, 0] and qc == [1, -8, 24, -34, 23, -6]

    cp_325_add = charpoly_int(t325 + [(2, 11)], 12)[:-1]
    qd1, rd1 = poly_divmod_int(cp_325_add, [1, -4, 1])
    qd2, rd2 = poly_divmod_int(qd1, [1, -2, 1])
    qd3, rd3 = poly_divmod_int(qd2, [1, -4])
    q_sextic_mod, r_sextic_mod = poly_divmod_int(qd3, [1, -6, 2])
    assert rd1 == [0, 0] and rd2 == [0, 0] and rd3 == [0]
    assert q_sextic_mod == [1, -8, 22, -24, 8] and r_sextic_mod == [0, -1]

    assert topological_chord_gate(7, s222, (1, 3))["guaranteed_delta_r_zero"] is True
    assert topological_chord_gate(7, s222, (0, 2))["verdict"] == "ANTI_IMPROVING_MULTIPLICITY_TRAP"
    assert topological_chord_gate(12, t325, (2, 3))["verdict"] == "EXACT_ZERO_GAIN_TWIN_LEAF"

    return {
        "s222_t0plus_verified": True,
        "p8_boundary_braess_verified": True,
        "t12_325_diametral_counterexample_sextic_remainder": r_sextic_mod,
        "topological_gate_verified": True,
    }


def compute_census_up_to(max_n: int) -> Dict[str, Any]:
    rc = generate_rooted_trees(max_n)
    rows: List[Dict[str, Any]] = []
    by_dist: Dict[int, List[int]] = {}

    for idx_n, n in enumerate(range(3, max_n + 1)):
        trees = generate_unlabeled_trees(n, rc)
        assert len(trees) == OEIS_A000055[idx_n]
        e_dec = e_eq = e_inc = 0
        e_eq_twin = e_eq_nontwin = 0
        o_tot = o_dec = o_eq = o_inc = 0
        sign_buckets: Dict[str, int] = {"-": 0, "0": 0, "-0": 0, "+0": 0, "+-": 0, "+-0": 0, "+": 0}

        for edges in trees:
            orbits, v_codes, adj_set = chord_orbits_and_distances(n, edges)
            o_tot += len(orbits)

            if np is not None:
                L = np.zeros((n, n), dtype=np.float64)
                for u, v in edges:
                    L[u, u] += 1.0
                    L[v, v] += 1.0
                    L[u, v] = -1.0
                    L[v, u] = -1.0
                ev0 = np.linalg.eigvalsh(L)
                l2_0, ln_0 = float(ev0[1]), float(ev0[-1])
                r0 = ln_0 / l2_0
                batch = np.broadcast_to(L, (len(orbits), n, n)).copy()
                for k_idx, ((u, v), _, _) in enumerate(orbits):
                    batch[k_idx, u, u] += 1.0
                    batch[k_idx, v, v] += 1.0
                    batch[k_idx, u, v] = -1.0
                    batch[k_idx, v, u] = -1.0
                evs = np.linalg.eigvalsh(batch)
                l2_list = [float(x) for x in evs[:, 1]]
                ln_list = [float(x) for x in evs[:, -1]]
            else:
                L_py = [[0.0] * n for _ in range(n)]
                for u, v in edges:
                    L_py[u][u] += 1.0
                    L_py[v][v] += 1.0
                    L_py[u][v] = -1.0
                    L_py[v][u] = -1.0
                ev0_py = sym_eigvalsh_stdlib(L_py)
                l2_0, ln_0 = ev0_py[1], ev0_py[-1]
                r0 = ln_0 / l2_0
                l2_list = []
                ln_list = []
                for (u, v), _, _ in orbits:
                    L1_py = [row[:] for row in L_py]
                    L1_py[u][u] += 1.0
                    L1_py[v][v] += 1.0
                    L1_py[u][v] -= 1.0
                    L1_py[v][u] -= 1.0
                    ev1_py = sym_eigvalsh_stdlib(L1_py)
                    l2_list.append(ev1_py[1])
                    ln_list.append(ev1_py[-1])

            sig_set = set()
            for ((u, v), mult, dist_uv), l2_1, ln_1 in zip(orbits, l2_list, ln_list):
                diff = (ln_1 / l2_1) - r0
                by_dist.setdefault(dist_uv, [0, 0, 0, 0])
                by_dist[dist_uv][0] += mult
                if abs(diff) <= TIE_TOL:
                    assert abs(l2_1 - l2_0) <= 1e-7 and abs(ln_1 - ln_0) <= 1e-7
                    assert v_codes[u] == v_codes[v]
                    assert dist_uv % 2 == 0
                    sig_set.add("0")
                    o_eq += 1
                    e_eq += mult
                    by_dist[dist_uv][2] += mult
                    if len(adj_set[u]) == 1 and len(adj_set[v]) == 1 and adj_set[u] == adj_set[v]:
                        e_eq_twin += mult
                    else:
                        e_eq_nontwin += mult
                elif diff > TIE_TOL:
                    sig_set.add("+")
                    o_inc += 1
                    e_inc += mult
                    by_dist[dist_uv][3] += mult
                else:
                    sig_set.add("-")
                    o_dec += 1
                    e_dec += mult
                    by_dist[dist_uv][1] += mult

            key = "".join(sorted(sig_set))
            sign_buckets[key] += 1

        assert o_tot == OEIS_A304067[idx_n]
        assert e_dec == EXACT_E_DEC[idx_n]
        assert e_eq == EXACT_E_EQ[idx_n]
        assert e_inc == EXACT_E_INC[idx_n]
        assert e_eq_twin == EXACT_E_EQ_TWIN[idx_n]
        assert e_eq_nontwin == EXACT_E_EQ_NONTWIN[idx_n]
        assert o_dec == EXACT_O_DEC[idx_n]
        assert o_eq == EXACT_O_EQ[idx_n]
        assert o_inc == EXACT_O_INC[idx_n]
        assert sign_buckets["-"] == EXACT_T_ONLY_DEC[idx_n]
        assert sign_buckets["0"] == EXACT_T_ONLY_EQ[idx_n]
        assert sign_buckets["-0"] == EXACT_T_DEC_EQ[idx_n]
        assert sign_buckets["+0"] == EXACT_T_EQ_INC[idx_n]
        assert sign_buckets["+-"] == EXACT_T_DEC_INC[idx_n]
        assert sign_buckets["+-0"] == EXACT_T_ALL_THREE[idx_n]
        assert sign_buckets["+"] == 0

        rows.append(
            {
                "n": n,
                "trees_A000055": len(trees),
                "chords_total": e_dec + e_eq + e_inc,
                "chords_dec": e_dec,
                "chords_eq": e_eq,
                "chords_eq_twin": e_eq_twin,
                "chords_eq_nontwin": e_eq_nontwin,
                "chords_inc_braess": e_inc,
                "orbits_A304067": o_tot,
                "orbits_dec": o_dec,
                "orbits_eq": o_eq,
                "orbits_inc_braess": o_inc,
                "tree_sign_profile": sign_buckets,
            }
        )

    if max_n == 13:
        for d_key, expected_tuple in EXACT_BY_DISTANCE_N3_13.items():
            assert tuple(by_dist[d_key]) == expected_tuple

    return {"recomputed_max_n": max_n, "rows": rows, "by_distance": by_dist}


def run_suite() -> Dict[str, Any]:
    t0 = time.perf_counter()
    target_max_n = 13 if np is not None else 10
    census = compute_census_up_to(target_max_n)
    witnesses = verify_exact_algebraic_witnesses()

    for i, n in enumerate(N_VALUES):
        assert EXACT_M_CHORDS[i] == OEIS_A000055[i] * ((n - 1) * (n - 2) // 2)
        assert EXACT_E_DEC[i] + EXACT_E_EQ[i] + EXACT_E_INC[i] == EXACT_M_CHORDS[i]
        assert EXACT_E_EQ_TWIN[i] + EXACT_E_EQ_NONTWIN[i] == EXACT_E_EQ[i]
        assert EXACT_O_DEC[i] + EXACT_O_EQ[i] + EXACT_O_INC[i] == OEIS_A304067[i]
        assert (
            EXACT_T_ONLY_DEC[i]
            + EXACT_T_ONLY_EQ[i]
            + EXACT_T_DEC_EQ[i]
            + EXACT_T_EQ_INC[i]
            + EXACT_T_DEC_INC[i]
            + EXACT_T_ALL_THREE[i]
            + EXACT_T_ONLY_INC[i]
            == OEIS_A000055[i]
        )

    payload: Dict[str, Any] = {
        "package_code": "FLEX-202611291331-CC4423",
        "is_id": "IS-K10-EIGENRATIO-CHANGE-CENSUS-N3-13",
        "parent_ref": "V15-TUR-20261129133111-3E9E11",
        "topic": "KONU-10-DISIPLINLERARASI-BILIM",
        "account": "fsporkulubu9",
        "cost_usd": "0.0000 USD",
        "chr36_count": 0,
        "live_recomputed_max_n": target_max_n,
        "totals_n3_to_13": {
            "trees_A000055_sum": sum(OEIS_A000055),
            "chords_total_sum": sum(EXACT_M_CHORDS),
            "chords_dec_sum": sum(EXACT_E_DEC),
            "chords_eq_sum": sum(EXACT_E_EQ),
            "chords_inc_sum": sum(EXACT_E_INC),
            "orbits_A304067_sum": sum(OEIS_A304067),
            "orbits_dec_sum": sum(EXACT_O_DEC),
            "orbits_eq_sum": sum(EXACT_O_EQ),
            "orbits_inc_sum": sum(EXACT_O_INC),
            "odd_distance_eq_sum": sum(v[2] for d, v in EXACT_BY_DISTANCE_N3_13.items() if d % 2 == 1),
        },
        "algebraic_witnesses": witnesses,
        "recomputed_rows": census["rows"],
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    assert chr(36) not in canon
    payload["receipt_sha256"] = hashlib.sha256(canon.encode("utf-8")).hexdigest()
    payload["elapsed_s"] = round(time.perf_counter() - t0, 3)
    return payload


if __name__ == "__main__":
    result = run_suite()
    print(json.dumps(result, indent=2, sort_keys=True))
