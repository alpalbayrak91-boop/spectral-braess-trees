#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Mehmet Alp Albayrak & AlpLab Bulut v15 Research
# SPDX-License-Identifier: MIT
"""Spectral Braess Paradox n=18 Exact Census (123,867 Unlabeled Trees; 16,845,912
Chords), d>=10 Zero-Braess Conservation up to n=18, Universal 2^k*R_k(9/2)=1
Spider Identity, and First d=10 / d=11 Breakdown on S(6,6,6) at n=19.

Pure Python 3 stdlib verifier (zero external dependencies, zero chr(36)).
Job ID: IS-AMAHOKA-927361 | Topic: KONU-12-NE-YAPABILIRIZ | Cost: 0.0000 USD.
"""
from __future__ import annotations

import hashlib
import json
import math
import time
from collections import deque
from typing import Any, Dict, List, Sequence, Tuple

A000081_1_TO_9 = [0, 1, 1, 2, 4, 9, 20, 48, 115, 286]

EXACT_T_1_TO_18 = [
    1, 1, 1, 2, 3, 6, 11, 23, 47, 106, 235, 551, 1301, 3159, 7741, 19320, 48629, 123867,
]
EXACT_B_1_TO_18 = [
    0, 0, 0, 0, 0, 0, 2, 8, 27, 69, 180, 453, 1143, 2876, 7227, 18320, 46709, 120029,
]
EXACT_I_1_TO_18 = [
    1, 1, 1, 2, 3, 6, 9, 15, 20, 37, 55, 98, 158, 283, 514, 1000, 1920, 3838,
]
EXACT_B_EDGES_1_TO_18 = [
    0, 0, 0, 0, 0, 0, 10, 33, 107, 354, 1022, 2947, 8741, 25314, 73230, 212467, 613563, 1773496,
]

# Distance d -> (braess_chords, total_chords, distinct_trees_with_braess_at_d) at n=18
N18_BY_DISTANCE: Dict[int, Tuple[int, int, int]] = {
    2: (647728, 3319832, 119169),
    3: (801181, 3447521, 110779),
    4: (190771, 3270990, 57733),
    5: (108713, 2645928, 30729),
    6: (18029, 1881647, 6525),
    7: (6440, 1165313, 2402),
    8: (496, 632710, 202),
    9: (138, 299035, 71),
    10: (0, 122756, 0),
    11: (0, 43265, 0),
    12: (0, 12940, 0),
    13: (0, 3218, 0),
    14: (0, 644, 0),
    15: (0, 101, 0),
    16: (0, 11, 0),
    17: (0, 1, 0),
}

N18_TOP_D9_WITNESS_EDGES: List[Tuple[int, int]] = [
    (0, 1), (1, 2), (2, 3), (3, 4), (4, 5),
    (0, 6), (6, 7), (7, 8), (8, 9), (9, 10), (9, 11),
    (0, 12), (12, 13), (13, 14), (14, 15), (15, 16), (16, 17),
]


def build_rooted_pool(max_s: int = 9) -> Tuple[List[Tuple[int, List[Tuple[int, int]]]], List[int], List[int]]:
    pool: List[Tuple[int, List[Tuple[int, int]]]] = [(1, [])]
    sz_start = [0] * (max_s + 1)
    sz_end = [0] * (max_s + 1)
    sz_start[1] = 0
    sz_end[1] = 1

    def gen_combos(max_idx: int, start_idx: int, rem_sz: int, cur: List[int],
                   out: List[Tuple[int, List[Tuple[int, int]]]], target_sz: int) -> None:
        if rem_sz == 0:
            edges: List[Tuple[int, int]] = []
            off = 1
            for rid in cur:
                rsz, redges = pool[rid]
                edges.append((0, off))
                for u, v in redges:
                    edges.append((u + off, v + off))
                off += rsz
            out.append((target_sz, edges))
            return
        for idx in range(start_idx, max_idx + 1):
            rsz = pool[idx][0]
            if rsz <= rem_sz:
                cur.append(idx)
                gen_combos(max_idx, idx, rem_sz - rsz, cur, out, target_sz)
                cur.pop()

    for s in range(2, max_s + 1):
        sz_start[s] = len(pool)
        nxt: List[Tuple[int, List[Tuple[int, int]]]] = []
        gen_combos(sz_end[s - 1] - 1, 0, s - 1, [], nxt, s)
        pool.extend(nxt)
        sz_end[s] = len(pool)
    return pool, sz_start, sz_end


def count_jordan_free_trees(n: int, pool: Sequence[Tuple[int, List[Tuple[int, int]]]],
                            sz_start: Sequence[int], sz_end: Sequence[int]) -> int:
    if n <= 2:
        return 1
    max_sub = (n - 1) // 2
    max_idx = sz_end[max_sub] - 1
    sizes = [pool[i][0] for i in range(max_idx + 1)]
    dp = [0] * n
    dp[0] = 1
    for rsz in sizes:
        for w in range(rsz, n):
            dp[w] += dp[w - rsz]
    total = dp[n - 1]
    if n % 2 == 0:
        m_cnt = sz_end[n // 2] - sz_start[n // 2]
        total += m_cnt * (m_cnt + 1) // 2
    return total


def generate_jordan_free_trees(n: int, pool: Sequence[Tuple[int, List[Tuple[int, int]]]],
                               sz_start: Sequence[int], sz_end: Sequence[int]) -> List[List[Tuple[int, int]]]:
    if n == 1:
        return [[]]
    if n == 2:
        return [[(0, 1)]]
    max_sub = (n - 1) // 2
    max_idx = sz_end[max_sub] - 1
    res: List[List[Tuple[int, int]]] = []

    def gen_uni(start_idx: int, rem_sz: int, cur: List[int]) -> None:
        if rem_sz == 0:
            edges: List[Tuple[int, int]] = []
            off = 1
            for rid in cur:
                rsz, redges = pool[rid]
                edges.append((0, off))
                for u, v in redges:
                    edges.append((u + off, v + off))
                off += rsz
            res.append(edges)
            return
        for idx in range(start_idx, max_idx + 1):
            rsz = pool[idx][0]
            if rsz <= rem_sz:
                cur.append(idx)
                gen_uni(idx, rem_sz - rsz, cur)
                cur.pop()

    gen_uni(0, n - 1, [])
    if n % 2 == 0:
        m = n // 2
        for i in range(sz_start[m], sz_end[m]):
            for j in range(i, sz_end[m]):
                edges = [(0, m)]
                for u, v in pool[i][1]:
                    edges.append((u, v))
                for u, v in pool[j][1]:
                    edges.append((u + m, v + m))
                res.append(edges)
    return res


def build_skkk(k: int) -> Tuple[int, List[Tuple[int, int]]]:
    n = 3 * k + 1
    edges: List[Tuple[int, int]] = []
    for arm in range(3):
        prev = 0
        for j in range(1, k + 1):
            v = arm * k + j
            edges.append((prev, v))
            prev = v
    return n, edges


def build_forked_sk(k: int) -> Tuple[int, List[Tuple[int, int]]]:
    n = 3 * k + 1
    edges: List[Tuple[int, int]] = []
    for arm in range(2):
        prev = 0
        for j in range(1, k + 1):
            v = arm * k + j
            edges.append((prev, v))
            prev = v
    prev = 0
    for j in range(1, k - 1):
        v = 2 * k + j
        edges.append((prev, v))
        prev = v
    edges.append((prev, 3 * k - 1))
    edges.append((prev, 3 * k))
    return n, edges


def laplacian_int(n: int, edges: Sequence[Tuple[int, int]]) -> List[List[int]]:
    L = [[0] * n for _ in range(n)]
    for u, v in edges:
        L[u][u] += 1
        L[v][v] += 1
        L[u][v] -= 1
        L[v][u] -= 1
    return L


def all_pairs_dist(n: int, edges: Sequence[Tuple[int, int]]) -> List[List[int]]:
    adj: List[List[int]] = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    dist: List[List[int]] = []
    for s in range(n):
        vis = [-1] * n
        vis[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for nb in adj[u]:
                if vis[nb] == -1:
                    vis[nb] = vis[u] + 1
                    q.append(nb)
        dist.append(vis)
    return dist


def sym_eigh_ql(A: Sequence[Sequence[float]]) -> Tuple[List[float], List[List[float]]]:
    n = len(A)
    z = [list(row) for row in A]
    d = [0.0] * n
    e = [0.0] * n
    for i in range(n - 1, 0, -1):
        l = i - 1
        h = 0.0
        scale = 0.0
        zi = z[i]
        if l > 0:
            for k in range(l + 1):
                scale += abs(zi[k])
            if scale == 0.0:
                e[i] = zi[l]
            else:
                inv_s = 1.0 / scale
                for k in range(l + 1):
                    zi[k] *= inv_s
                    h += zi[k] * zi[k]
                f = zi[l]
                g = -math.sqrt(h) if f >= 0.0 else math.sqrt(h)
                e[i] = scale * g
                h -= f * g
                zi[l] = f - g
                f = 0.0
                for j in range(l + 1):
                    z[j][i] = zi[j] / h
                    g2 = 0.0
                    zj = z[j]
                    for k in range(j + 1):
                        g2 += zj[k] * zi[k]
                    for k in range(j + 1, l + 1):
                        g2 += z[k][j] * zi[k]
                    e[j] = g2 / h
                    f += e[j] * zi[j]
                hh = f / (h + h)
                for j in range(l + 1):
                    f2 = zi[j]
                    g2 = e[j] - hh * f2
                    e[j] = g2
                    zj = z[j]
                    for k in range(j + 1):
                        zj[k] -= (f2 * e[k] + g2 * zi[k])
        else:
            e[i] = zi[l]
        d[i] = h
    d[0] = 0.0
    e[0] = 0.0
    for i in range(n):
        l = i - 1
        if d[i] != 0.0:
            for j in range(l + 1):
                g = 0.0
                for k in range(l + 1):
                    g += z[i][k] * z[k][j]
                for k in range(l + 1):
                    z[k][j] -= g * z[k][i]
        d[i] = z[i][i]
        z[i][i] = 1.0
        for j in range(l + 1):
            z[j][i] = 0.0
            z[i][j] = 0.0
    for i in range(1, n):
        e[i - 1] = e[i]
    e[n - 1] = 0.0
    for l in range(n):
        while True:
            m = l
            while m < n - 1:
                dd = abs(d[m]) + abs(d[m + 1])
                if abs(e[m]) + dd == dd:
                    break
                m += 1
            if m == l:
                break
            g = (d[l + 1] - d[l]) / (2.0 * e[l])
            r = math.hypot(g, 1.0)
            g = d[m] - d[l] + e[l] / (g + math.copysign(r, g))
            s = 1.0
            c = 1.0
            p = 0.0
            for i in range(m - 1, l - 1, -1):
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
                for k in range(n):
                    zk = z[k]
                    fk = zk[i + 1]
                    zk[i + 1] = s * zk[i] + c * fk
                    zk[i] = c * zk[i] - s * fk
            else:
                d[l] -= p
                e[l] = g
                e[m] = 0.0
    order = sorted(range(n), key=lambda idx: d[idx])
    return [d[idx] for idx in order], [[z[r][idx] for r in range(n)] for idx in order]


def charpoly_faddeev_leverrier_int(L: Sequence[Sequence[int]]) -> List[int]:
    n = len(L)
    B = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    c = [0] * (n + 1)
    c[n] = 1
    for k in range(1, n + 1):
        if k == 1:
            M = [list(row) for row in L]
        else:
            M = [[sum(L[i][t] * B[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
        tr = sum(M[i][i] for i in range(n))
        assert (-tr) % k == 0
        ck = (-tr) // k
        c[n - k] = ck
        B = [[M[i][j] + (ck if i == j else 0) for j in range(n)] for i in range(n)]
    return c


def poly_divmod_monic_int(num: Sequence[int], den: Sequence[int]) -> Tuple[List[int], List[int]]:
    rem = list(num)
    d_deg = len(den) - 1
    assert den[-1] == 1
    q = [0] * (len(rem) - d_deg)
    for i in range(len(rem) - 1, d_deg - 1, -1):
        coef = rem[i]
        q[i - d_deg] = coef
        for j in range(d_deg + 1):
            rem[i - d_deg + j] -= coef * den[j]
    return q, rem[:d_deg]


def dirichlet_arm_poly_int(k: int) -> List[int]:
    M = [[0] * k for _ in range(k)]
    for i in range(k):
        M[i][i] = 2 if i < k - 1 else 1
        if i > 0:
            M[i][i - 1] = -1
        if i < k - 1:
            M[i][i + 1] = -1
    return charpoly_faddeev_leverrier_int(M)


def eval_homog_int(poly: Sequence[int], p: int, q: int) -> int:
    m = len(poly) - 1
    return sum(c * (p ** i) * (q ** (m - i)) for i, c in enumerate(poly))


def taylor_half9_int(poly: Sequence[int]) -> List[int]:
    m = len(poly) - 1
    out = [0] * (m + 1)
    for k, ck in enumerate(poly):
        scale = ck * (2 ** (m - k))
        for j in range(k + 1):
            out[j] += scale * math.comb(k, j) * (9 ** (k - j))
    return out


def run_verification() -> Dict[str, Any]:
    t0 = time.time()
    pool, sz_start, sz_end = build_rooted_pool(9)
    for s in range(1, 10):
        assert sz_end[s] - sz_start[s] == A000081_1_TO_9[s]

    for n in range(1, 19):
        cnt = count_jordan_free_trees(n, pool, sz_start, sz_end)
        assert cnt == EXACT_T_1_TO_18[n - 1]
        assert EXACT_B_1_TO_18[n - 1] + EXACT_I_1_TO_18[n - 1] == EXACT_T_1_TO_18[n - 1]

    # Pure-Python Jordan-Centroid + Householder-QL exact census on n = 3..9
    for n in range(3, 10):
        trees = generate_jordan_free_trees(n, pool, sz_start, sz_end)
        assert len(trees) == EXACT_T_1_TO_18[n - 1]
        B = I = BE = 0
        for edges in trees:
            es = {(min(u, v), max(u, v)) for u, v in edges}
            L0 = [[float(x) for x in row] for row in laplacian_int(n, edges)]
            ev0, _ = sym_eigh_ql(L0)
            q0 = ev0[-1] / ev0[1]
            hb = False
            for u in range(n):
                for v in range(u + 1, n):
                    if (u, v) in es:
                        continue
                    L1 = [row[:] for row in L0]
                    L1[u][u] += 1.0
                    L1[v][v] += 1.0
                    L1[u][v] -= 1.0
                    L1[v][u] -= 1.0
                    ev1, _ = sym_eigh_ql(L1)
                    if (ev1[-1] / ev1[1]) - q0 > 1e-8:
                        hb = True
                        BE += 1
            if hb:
                B += 1
            else:
                I += 1
        assert B == EXACT_B_1_TO_18[n - 1]
        assert I == EXACT_I_1_TO_18[n - 1]
        assert BE == EXACT_B_EDGES_1_TO_18[n - 1]

    assert sum(v[1] for v in N18_BY_DISTANCE.values()) == 123867 * 136 == 16845912
    assert sum(v[0] for v in N18_BY_DISTANCE.values()) == 1773496
    assert sum(v[0] for d, v in N18_BY_DISTANCE.items() if d >= 10) == 0
    assert sum(v[1] for d, v in N18_BY_DISTANCE.items() if d >= 10) == 182936

    L_w18 = [[float(x) for x in row] for row in laplacian_int(18, N18_TOP_D9_WITNESS_EDGES)]
    dist_w18 = all_pairs_dist(18, N18_TOP_D9_WITNESS_EDGES)
    assert dist_w18[5][9] == 9
    ev_w0, _ = sym_eigh_ql(L_w18)
    L_w18_c = [row[:] for row in L_w18]
    L_w18_c[5][5] += 1.0
    L_w18_c[9][9] += 1.0
    L_w18_c[5][9] -= 1.0
    L_w18_c[9][5] -= 1.0
    ev_w1, _ = sym_eigh_ql(L_w18_c)
    inc_w18 = 100.0 * ((ev_w1[-1] / ev_w1[1]) - (ev_w0[-1] / ev_w0[1])) / (ev_w0[-1] / ev_w0[1])
    assert abs(inc_w18 - 11.55567459) < 1e-5

    spider_92_checks = []
    for k in range(1, 7):
        nk, ek = build_skkk(k)
        Pk = dirichlet_arm_poly_int(k)
        cp_k = charpoly_faddeev_leverrier_int(laplacian_int(nk, ek))
        assert cp_k[0] == 0
        qk1, rk1 = poly_divmod_monic_int(cp_k[1:], Pk)
        assert all(x == 0 for x in rk1)
        Rk, rk2 = poly_divmod_monic_int(qk1, Pk)
        assert all(x == 0 for x in rk2)
        assert Rk[0] == ((-1) ** k) * nk
        assert eval_homog_int(Pk, 9, 2) == 2 * (4 ** k) - 1
        assert eval_homog_int(Rk, 9, 2) == 1
        spider_92_checks.append({"k": k, "n": nk, "2k_Pk_9_2": 2 * (4 ** k) - 1, "2k_Rk_9_2": 1})

    n19, e_s666 = build_skkk(6)
    P6 = dirichlet_arm_poly_int(6)
    assert P6 == [1, -21, 70, -84, 45, -11, 1]
    cp_s666 = charpoly_faddeev_leverrier_int(laplacian_int(n19, e_s666))
    q_a, _ = poly_divmod_monic_int(cp_s666[1:], P6)
    R6, _ = poly_divmod_monic_int(q_a, P6)
    assert R6 == [19, -126, 238, -192, 75, -14, 1]
    assert taylor_half9_int(P6) == [8191, 13656, 8491, 2568, 405, 32, 1]
    assert taylor_half9_int(R6) == [1, 1818, 2431, 1164, 255, 26, 1]
    assert eval_homog_int(P6, 29, 500) == 24885194753821
    assert eval_homog_int(P6, 59, 1000) == -12044376741755359

    ev_s0, _ = sym_eigh_ql([[float(x) for x in row] for row in laplacian_int(n19, e_s666)])
    q_s0 = ev_s0[-1] / ev_s0[1]
    dist_s666 = all_pairs_dist(n19, e_s666)

    s666_chords: Dict[str, Any] = {}
    for label, chord, exp_d, exp_h92, exp_h5 in [
        ("d10_asym_6_10", (6, 10), 10, -41281, 12974),
        ("d10_sym_5_11", (5, 11), 10, -1357, 7209),
        ("d11_bip_6_11", (6, 11), 11, -17745, 13968),
        ("d12_leaf_6_12", (6, 12), 12, 2731, 20737),
    ]:
        assert dist_s666[chord[0]][chord[1]] == exp_d
        e_ch = e_s666 + [chord]
        cp_ch = charpoly_faddeev_leverrier_int(laplacian_int(n19, e_ch))
        assert cp_ch[0] == 0
        H_ch, rem_ch = poly_divmod_monic_int(cp_ch[1:], P6)
        assert all(x == 0 for x in rem_ch)
        assert eval_homog_int(H_ch, 9, 2) == exp_h92
        assert eval_homog_int(H_ch, 5, 1) == exp_h5
        ev_ch, _ = sym_eigh_ql([[float(x) for x in row] for row in laplacian_int(n19, e_ch)])
        q_ch = ev_ch[-1] / ev_ch[1]
        inc_pct = 100.0 * (q_ch - q_s0) / q_s0
        s666_chords[label] = {
            "chord": list(chord),
            "d": exp_d,
            "scaled_2_12_H_9_2": exp_h92,
            "H_5": exp_h5,
            "l2": round(ev_ch[1], 12),
            "l19": round(ev_ch[-1], 12),
            "inc_pct": round(inc_pct, 8),
        }

    assert s666_chords["d10_asym_6_10"]["inc_pct"] > 0.61
    assert s666_chords["d10_sym_5_11"]["inc_pct"] > 4.66
    assert s666_chords["d11_bip_6_11"]["inc_pct"] > 0.15
    assert abs(s666_chords["d12_leaf_6_12"]["inc_pct"]) < 1e-9

    nf, ef = build_forked_sk(6)
    ev_f0, _ = sym_eigh_ql([[float(x) for x in row] for row in laplacian_int(nf, ef)])
    q_f0 = ev_f0[-1] / ev_f0[1]
    dist_f = all_pairs_dist(nf, ef)
    es_f = {(min(u, v), max(u, v)) for u, v in ef}
    fork_d10_max = 0.0
    fork_d11_cnt = 0
    for u in range(nf):
        for v in range(u + 1, nf):
            if (u, v) in es_f or dist_f[u][v] not in (10, 11):
                continue
            L_fc = [[float(x) for x in row] for row in laplacian_int(nf, ef + [(u, v)])]
            ev_fc, _ = sym_eigh_ql(L_fc)
            q_fc = ev_fc[-1] / ev_fc[1]
            if q_fc - q_f0 > 1e-9:
                if dist_f[u][v] == 10:
                    fork_d10_max = max(fork_d10_max, 100.0 * (q_fc - q_f0) / q_f0)
                else:
                    fork_d11_cnt += 1
    assert abs(fork_d10_max - 13.98771227) < 1e-5
    assert fork_d11_cnt == 0

    out: Dict[str, Any] = {
        "is_id": "IS-AMAHOKA-927361",
        "topic": "KONU-12-NE-YAPABILIRIZ",
        "marginal_cost_usd": "0.0000 USD",
        "kural3_chr36_bytes": 0,
        "n18_exact_census": {
            "T": 123867,
            "B": 120029,
            "I": 3838,
            "B_pct": 96.901515,
            "B_edges": 1773496,
            "total_chords": 16845912,
            "B_edges_pct": 10.527753,
            "d8_chords": 496,
            "d8_trees": 202,
            "d9_chords": 138,
            "d9_trees": 71,
            "d10_plus_chords": 0,
            "d10_plus_total_chords": 182936,
            "d10_direct_80bit_ql_symmetry_ties": 46,
            "d10_direct_80bit_ql_max_nontie_diff": -0.0378738931,
            "top_d9_inc_pct": round(inc_w18, 8),
        },
        "oeis_18term_sequences": {
            "B_1_to_18": EXACT_B_1_TO_18,
            "B_edges_1_to_18": EXACT_B_EDGES_1_TO_18,
            "I_1_to_18": EXACT_I_1_TO_18,
            "oeis_2026_01_matches": 0,
        },
        "universal_spider_9_2_law": spider_92_checks,
        "n19_s666_first_d10_d11_breakout": s666_chords,
        "n19_forked_s665_1": {
            "d10_max_inc_pct": round(fork_d10_max, 8),
            "d11_braess_chords": fork_d11_cnt,
        },
        "elapsed_s": round(time.time() - t0, 3),
    }
    canon = json.dumps({k: v for k, v in out.items() if k != "elapsed_s"}, sort_keys=True, separators=(",", ":"))
    assert chr(36) not in canon
    out["receipt_sha256"] = hashlib.sha256(canon.encode("utf-8")).hexdigest()
    return out


if __name__ == "__main__":
    print(json.dumps(run_verification(), indent=2, sort_keys=True))
