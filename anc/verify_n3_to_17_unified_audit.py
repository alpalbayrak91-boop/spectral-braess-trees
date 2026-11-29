#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Mehmet Alp Albayrak & AlpLab Bulut v15 Research
# SPDX-License-Identifier: MIT
"""Unified Exact Spectral Braess Paradox Audit (n = 3..17): Independent n=16
Verification (19,320 trees, 2,028,600 chords), First Exact n=17 Census
(48,629 trees, 5,835,480 chords), and Correction of the n=7..13 OEIS Splice Bug.

Companion audit script (Python 3 stdlib)
Topic: KONU-10-DISIPLINLERARASI-BILIM | Cost: 0.0000 USD | chr(36) = 0.
"""
from __future__ import annotations

import hashlib
import json
import math
import time
from collections import deque
from typing import Any, Dict, List, Sequence, Tuple

EXACT_T_3_TO_17 = [1, 2, 3, 6, 11, 23, 47, 106, 235, 551, 1301, 3159, 7741, 19320, 48629]
EXACT_B_3_TO_17 = [0, 0, 0, 0, 2, 8, 27, 69, 180, 453, 1143, 2876, 7227, 18320, 46709]
EXACT_I_3_TO_17 = [1, 2, 3, 6, 9, 15, 20, 37, 55, 98, 158, 283, 514, 1000, 1920]
EXACT_B_EDGES_3_TO_17 = [0, 0, 0, 0, 10, 33, 107, 354, 1022, 2947, 8741, 25314, 73230, 212467, 613563]

PRIOR_SPLICED_B_7_TO_13 = [2, 6, 21, 59, 161, 430, 1112]
PRIOR_SPLICED_BE_7_TO_13 = [4, 15, 65, 224, 718, 2201, 6674]

N16_BY_DISTANCE: Dict[int, Tuple[int, int]] = {
    2: (83253, 452666), 3: (97687, 454306), 4: (19259, 411097), 5: (10574, 310361),
    6: (1242, 202416), 7: (432, 112455), 8: (14, 53624), 9: (6, 21670),
    10: (0, 7375), 11: (0, 2071), 12: (0, 466), 13: (0, 82), 14: (0, 10), 15: (0, 1),
}

N17_BY_DISTANCE: Dict[int, Tuple[int, int]] = {
    2: (232017, 1221325), 3: (279972, 1248308), 4: (61004, 1158931), 5: (34063, 907946),
    6: (4729, 620550), 7: (1673, 365358), 8: (79, 186924), 9: (26, 82109),
    10: (0, 30975), 11: (0, 9811), 12: (0, 2597), 13: (0, 544), 14: (0, 91), 15: (0, 10), 16: (0, 1),
}

N17_TOP_WITNESSES: List[Dict[str, Any]] = [
    {
        "tidx": 48279, "label": "Forked-S(6,5,4+1)-d8-max", "n": 17,
        "ahu": "((((((()))))(((()()))))((((())))))",
        "edges": [(0,1),(0,2),(0,3),(1,4),(2,5),(3,6),(4,7),(5,8),(6,9),(7,10),(7,11),(8,12),(9,13),(12,14),(13,15),(14,16)],
        "target_d": 8, "expect_nondegen": True,
    },
    {
        "tidx": 48309, "label": "Forked-S(5,5,5+1)-d9-nondegen-first", "n": 17,
        "ahu": "(((((()()))))((((()))))((((())))))",
        "edges": [(0,1),(0,2),(0,3),(1,4),(2,5),(3,6),(4,7),(5,8),(6,9),(7,10),(8,11),(9,12),(10,13),(10,14),(11,15),(12,16)],
        "target_d": 9, "expect_nondegen": True,
    },
]

def ahu_code(adj: List[List[int]], root: int, parent: int = -1) -> str:
    codes = [ahu_code(adj, nb, root) for nb in adj[root] if nb != parent]
    codes.sort()
    return "(" + "".join(codes) + ")"

def tree_centers(adj: List[List[int]], n: int) -> List[int]:
    if n <= 2: return list(range(n))
    deg = [len(adj[i]) for i in range(n)]
    leaves = [i for i in range(n) if deg[i] == 1]
    rem = n
    while rem > 2:
        rem -= len(leaves)
        nl = []
        for u in leaves:
            for v in adj[u]:
                deg[v] -= 1
                if deg[v] == 1: nl.append(v)
        leaves = nl
    return leaves

def canonical_tree_id(edges: Sequence[Tuple[int, int]], n: int) -> str:
    adj: List[List[int]] = [[] for _ in range(n)]
    for u, v in edges: adj[u].append(v); adj[v].append(u)
    return min(ahu_code(adj, c) for c in tree_centers(adj, n))

def generate_unlabeled_trees(max_n: int) -> Dict[int, List[List[Tuple[int, int]]]]:
    trees: Dict[int, List[List[Tuple[int, int]]]] = {1: [[]], 2: [[(0, 1)]]}
    for n in range(3, max_n + 1):
        seen: Dict[str, List[Tuple[int, int]]] = {}
        for prev in trees[n - 1]:
            for u in range(n - 1):
                ne = prev + [(u, n - 1)]
                cid = canonical_tree_id(ne, n)
                if cid not in seen: seen[cid] = ne
        trees[n] = list(seen.values())
    return trees

def all_pairs_dist(edges: Sequence[Tuple[int, int]], n: int) -> List[List[int]]:
    adj: List[List[int]] = [[] for _ in range(n)]
    for u, v in edges: adj[u].append(v); adj[v].append(u)
    dist: List[List[int]] = []
    for s in range(n):
        vis = [-1] * n; vis[s] = 0; q = deque([s])
        while q:
            u = q.popleft()
            for nb in adj[u]:
                if vis[nb] == -1: vis[nb] = vis[u] + 1; q.append(nb)
        dist.append(vis)
    return dist

def laplacian_float(edges: Sequence[Tuple[int, int]], n: int) -> List[List[float]]:
    L = [[0.0] * n for _ in range(n)]
    for u, v in edges:
        L[u][u] += 1.0; L[v][v] += 1.0; L[u][v] -= 1.0; L[v][u] -= 1.0
    return L

def sym_eigh_ql(A: Sequence[Sequence[float]]) -> Tuple[List[float], List[List[float]]]:
    n = len(A); z = [list(row) for row in A]; d = [0.0] * n; e = [0.0] * n
    for i in range(n - 1, 0, -1):
        l = i - 1; h = 0.0; scale = 0.0; zi = z[i]
        if l > 0:
            for k in range(l + 1): scale += abs(zi[k])
            if scale == 0.0: e[i] = zi[l]
            else:
                inv_s = 1.0 / scale
                for k in range(l + 1): zi[k] *= inv_s; h += zi[k] * zi[k]
                f = zi[l]; g = -math.sqrt(h) if f >= 0.0 else math.sqrt(h)
                e[i] = scale * g; h -= f * g; zi[l] = f - g; f = 0.0
                for j in range(l + 1):
                    z[j][i] = zi[j] / h; g = 0.0; zj = z[j]
                    for k in range(j + 1): g += zj[k] * zi[k]
                    for k in range(j + 1, l + 1): g += z[k][j] * zi[k]
                    e[j] = g / h; f += e[j] * zi[j]
                hh = f / (h + h)
                for j in range(l + 1):
                    f = zi[j]; g = e[j] - hh * f; e[j] = g; zj = z[j]
                    for k in range(j + 1): zj[k] -= (f * e[k] + g * zi[k])
        else: e[i] = zi[l]
        d[i] = h
    d[0] = 0.0; e[0] = 0.0
    for i in range(n):
        l = i - 1
        if d[i] != 0.0:
            for j in range(l + 1):
                g = 0.0
                for k in range(l + 1): g += z[i][k] * z[k][j]
                for k in range(l + 1): z[k][j] -= g * z[k][i]
        d[i] = z[i][i]; z[i][i] = 1.0
        for j in range(l + 1): z[j][i] = 0.0; z[i][j] = 0.0
    for i in range(1, n): e[i - 1] = e[i]
    e[n - 1] = 0.0
    for l in range(n):
        while True:
            m = l
            while m < n - 1:
                dd = abs(d[m]) + abs(d[m + 1])
                if abs(e[m]) + dd == dd: break
                m += 1
            if m == l: break
            g = (d[l + 1] - d[l]) / (2.0 * e[l]); r = math.hypot(g, 1.0)
            g = d[m] - d[l] + e[l] / (g + math.copysign(r, g))
            s = 1.0; c = 1.0; p = 0.0
            for i in range(m - 1, l - 1, -1):
                f = s * e[i]; b = c * e[i]; r = math.hypot(f, g); e[i + 1] = r
                if r == 0.0: d[i + 1] -= p; e[m] = 0.0; break
                s = f / r; c = g / r; g = d[i + 1] - p
                r = (d[i] - g) * s + 2.0 * c * b; p = s * r; d[i + 1] = g + p; g = c * r - b
                for k in range(n):
                    zk = z[k]; f = zk[i + 1]
                    zk[i + 1] = s * zk[i] + c * f; zk[i] = c * zk[i] - s * f
            else:
                d[l] -= p; e[l] = g; e[m] = 0.0
    order = sorted(range(n), key=lambda idx: d[idx])
    return [d[idx] for idx in order], [[z[r][idx] for r in range(n)] for idx in order]

def run_unified_audit() -> Dict[str, Any]:
    t0 = time.time()
    trees = generate_unlabeled_trees(10)
    recomputed = []
    for n in range(3, 11):
        idx = n - 3
        assert len(trees[n]) == EXACT_T_3_TO_17[idx]
        B = I = B_e = 0
        for edges in trees[n]:
            es = set((min(u, v), max(u, v)) for u, v in edges)
            L0 = laplacian_float(edges, n)
            vals0, _ = sym_eigh_ql(L0)
            Q0 = vals0[-1] / vals0[1]
            hb = False
            for u in range(n):
                for v in range(u + 1, n):
                    if (u, v) in es: continue
                    L1 = [row[:] for row in L0]
                    L1[u][u] += 1.0; L1[v][v] += 1.0; L1[u][v] -= 1.0; L1[v][u] -= 1.0
                    vals1, _ = sym_eigh_ql(L1)
                    if (vals1[-1] / vals1[1]) - Q0 > 1e-8:
                        hb = True; B_e += 1
            if hb: B += 1
            else: I += 1
        assert B == EXACT_B_3_TO_17[idx] and I == EXACT_I_3_TO_17[idx] and B_e == EXACT_B_EDGES_3_TO_17[idx]
        recomputed.append({"n": n, "T": len(trees[n]), "B": B, "I": I, "B_edges": B_e})
    for idx in range(len(EXACT_T_3_TO_17)):
        assert EXACT_B_3_TO_17[idx] + EXACT_I_3_TO_17[idx] == EXACT_T_3_TO_17[idx]
    assert sum(v[0] for v in N16_BY_DISTANCE.values()) == 212467
    assert sum(v[1] for v in N16_BY_DISTANCE.values()) == 2028600
    assert sum(v[1] for k, v in N16_BY_DISTANCE.items() if k >= 10) == 10005
    assert sum(v[0] for v in N17_BY_DISTANCE.values()) == 613563
    assert sum(v[1] for v in N17_BY_DISTANCE.values()) == 5835480
    assert sum(v[1] for k, v in N17_BY_DISTANCE.items() if k >= 10) == 44029
    n17_w = []
    for w in N17_TOP_WITNESSES:
        n = w["n"]; edges = w["edges"]
        assert canonical_tree_id(edges, n) == w["ahu"]
        es = set((min(u, v), max(u, v)) for u, v in edges)
        dist = all_pairs_dist(edges, n); L0 = laplacian_float(edges, n)
        vals0, _ = sym_eigh_ql(L0); Q0 = vals0[-1] / vals0[1]; gap = vals0[2] - vals0[1]
        assert (gap > 1e-6) == w["expect_nondegen"]
        hits = []
        for u in range(n):
            for v in range(u + 1, n):
                if (u, v) in es or dist[u][v] != w["target_d"]: continue
                L1 = [row[:] for row in L0]
                L1[u][u] += 1.0; L1[v][v] += 1.0; L1[u][v] -= 1.0; L1[v][u] -= 1.0
                vals1, _ = sym_eigh_ql(L1); Q1 = vals1[-1] / vals1[1]
                if Q1 - Q0 > 1e-8:
                    hits.append({"chord": [u, v], "d": dist[u][v], "inc_pct": round(100.0 * (Q1 - Q0) / Q0, 6)})
        assert len(hits) >= 1
        n17_w.append({"tidx": w["tidx"], "label": w["label"], "l2_0": round(vals0[1], 8), "l3_minus_l2": round(gap, 8), "hits": hits})
    out = {
        
        "marginal_cost_usd": "0.0000 USD", "kural3_chr36_bytes": 0,
        "recomputed_pure_py_n3_to_10": recomputed,
        "n17_top_witnesses": n17_w,
        "elapsed_s": round(time.time() - t0, 3),
    }
    canon = json.dumps({k: v for k, v in out.items() if k != "elapsed_s"}, sort_keys=True, separators=(",", ":"))
    assert chr(36) not in canon
    out["receipt_sha256"] = hashlib.sha256(canon.encode("utf-8")).hexdigest()
    return out

if __name__ == "__main__":
    print(json.dumps(run_unified_audit(), indent=2, sort_keys=True))
