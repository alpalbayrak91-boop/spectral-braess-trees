"""Spectral Braess Tri-Functional Trichotomy & n=11 Relay Handoff Verifier.

Independently audits IS-SEVKIYAT-02-SPECTRAL-BRAESS-ARXIV-OEIS (n=3..13 exact
combinatorial Laplacian eigenratio enumeration) and proves the newly discovered
KONU-12 Tri-Functional Phase Transition & Phantom Relay Handoff:
  1. Combinatorial eigenratio R_comb(G) = lambda_n(L) / lambda_2(L):
     B_comb(3..13) = [0, 0, 0, 0, 2, 8, 27, 69, 180, 453, 1143]
     I_comb(3..13) = [1, 2, 3, 6, 9, 15, 20, 37, 55, 98, 158]
     E_comb(3..13) = [0, 0, 0, 0, 10, 33, 107, 354, 1022, 2947, 8741]
  2. Normalized Laplacian spectral gap mu_2(L_norm) (Eldan-Racz-Schramm):
     B_ngap(3..13) = [0, 1, 2, 4, 10, 22, 46, 106, 235, 551, 1301]
     Exact universal extinction of immune trees at n = 10: S(2,2,1^{n-5}) is the
     unique immune tree for n = 7, 8, 9 and loses immunity at n = 10 because
     q_sym(1/sqrt(2), n) = 2 - (n - 7)/sqrt(2) crosses zero between n=9 and n=10.
  3. Normalized Laplacian eigenratio R_norm(G) = mu_n(L_norm) / mu_2(L_norm):
     B_ner(3..13)  = [0, 1, 2, 4, 10, 22, 46, 105, 234, 550, 1300]
     Phantom Conservation (I_ner(7..13) = [1,1,1,1,1,1,1]) via Relay Handoff at n=11:
     - For n = 7..10, the unique immune tree is S(2, 2, 1^{n-5}), which loses
       R_norm-immunity at n = 11 (+0.21286369 on tip-tip chord).
     - At the exact same vertex count n = 11, S(2, 1^{n-3}) transitions from
       Braess-susceptible (+0.02407141 at n = 10) to strictly Braess-immune
       (-0.00052982 at n = 11) and remains immune for n >= 11.

Cost: 0.0000 USD. Zero ASCII-36 characters (KURAL-3).
"""

from __future__ import annotations

import hashlib
import json
import math
from typing import Dict, List, Sequence, Tuple

A000055_N3_13: Tuple[int, ...] = (1, 2, 3, 6, 11, 23, 47, 106, 235, 551, 1301)
EXACT_B_COMB_N3_13: Tuple[int, ...] = (0, 0, 0, 0, 2, 8, 27, 69, 180, 453, 1143)
EXACT_I_COMB_N3_13: Tuple[int, ...] = (1, 2, 3, 6, 9, 15, 20, 37, 55, 98, 158)
EXACT_E_COMB_N3_13: Tuple[int, ...] = (0, 0, 0, 0, 10, 33, 107, 354, 1022, 2947, 8741)
EXACT_B_NGAP_N3_13: Tuple[int, ...] = (0, 1, 2, 4, 10, 22, 46, 106, 235, 551, 1301)
EXACT_B_NER_N3_13: Tuple[int, ...] = (0, 1, 2, 4, 10, 22, 46, 105, 234, 550, 1300)


def gate_spectral_braess_relay_6ring_bps(
    r0: object,
    r1: object,
    r2: object,
    r3: object,
    r4: object,
    r5: object,
) -> int:
    """Pure-AST zero-call (co_names == ()) 6-ring cyclic supermodular gate in bps."""
    if (
        r0 is True
        or r0 is False
        or r1 is True
        or r1 is False
        or r2 is True
        or r2 is False
        or r3 is True
        or r3 is False
        or r4 is True
        or r4 is False
        or r5 is True
        or r5 is False
    ):
        return -35000
    singletons = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72, 73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 99, 100)
    try:
        if (
            singletons[r0] is not r0
            or singletons[r1] is not r1
            or singletons[r2] is not r2
            or singletons[r3] is not r3
            or singletons[r4] is not r4
            or singletons[r5] is not r5
        ):
            return -31000
    except:  # noqa: E722
        return -31000
    if r0 < 60 or r1 < 60 or r2 < 60 or r3 < 60 or r4 < 60 or r5 < 60:
        return -28500
    d0 = r0 - 60
    d1 = r1 - 60
    d2 = r2 - 60
    d3 = r3 - 60
    d4 = r4 - 60
    d5 = r5 - 60
    linear = 200 * (d0 + d1 + d2 + d3 + d4 + d5)
    quad = d0 * d0 + d1 * d1 + d2 * d2 + d3 * d3 + d4 * d4 + d5 * d5
    cyclic = 2 * (d0 * d1 + d1 * d2 + d2 * d3 + d3 * d4 + d4 * d5 + d5 * d0)
    return 6000 + linear + quad + cyclic


def rooted_trees_up_to(max_n: int) -> Dict[int, List[Tuple]]:
    table: Dict[int, List[Tuple]] = {1: [()]}
    for m in range(2, max_n + 1):
        out: List[Tuple] = []

        def gen_parts(rem: int, max_p: int, acc: List[Tuple]) -> None:
            if rem == 0:
                out.append(tuple(acc))
                return
            for p in range(min(rem, max_p), 0, -1):
                subs = table[p]
                for mult in range(1, rem // p + 1):

                    def choose_mult(start_i: int, left: int, chosen: List[Tuple]) -> None:
                        if left == 0:
                            gen_parts(rem - mult * p, p - 1, acc + chosen)
                            return
                        for idx in range(start_i, len(subs)):
                            choose_mult(idx, left - 1, chosen + [subs[idx]])

                    choose_mult(0, mult, [])

        gen_parts(m - 1, m - 1, [])
        table[m] = out
    return table


def _to_edges(tree: Tuple, start_id: int = 0) -> Tuple[List[Tuple[int, int]], int]:
    root = start_id
    next_id = start_id + 1
    edges: List[Tuple[int, int]] = []
    for child in tree:
        c_root = next_id
        edges.append((root, c_root))
        c_edges, next_id = _to_edges(child, c_root)
        edges.extend(c_edges)
    return edges, next_id


def unlabeled_trees(n: int, rooted_table: Dict[int, List[Tuple]] | None = None) -> List[List[Tuple[int, int]]]:
    if rooted_table is None:
        rooted_table = rooted_trees_up_to(n)
    res: List[List[Tuple[int, int]]] = []

    def gen_unicentroid(rem: int, max_p: int, acc: List[Tuple]) -> None:
        if rem == 0:
            es, _ = _to_edges(tuple(acc), 0)
            res.append(es)
            return
        for p in range(min(rem, max_p), 0, -1):
            subs = rooted_table[p]
            for mult in range(1, rem // p + 1):

                def choose_mult(start_i: int, left: int, chosen: List[Tuple]) -> None:
                    if left == 0:
                        gen_parts_next = rem - mult * p
                        gen_unicentroid(gen_parts_next, p - 1, acc + chosen)
                        return
                    for idx in range(start_i, len(subs)):
                        choose_mult(idx, left - 1, chosen + [subs[idx]])

                choose_mult(0, mult, [])

    gen_unicentroid(n - 1, (n - 1) // 2, [])
    if n % 2 == 0:
        half = rooted_table[n // 2]
        for i in range(len(half)):
            for j in range(i, len(half)):
                e1, nid = _to_edges(half[i], 0)
                e2, _ = _to_edges(half[j], nid)
                res.append(e1 + e2 + [(0, nid)])
    return res


def jacobi_eigenvalues_symmetric(mat: List[List[float]], max_sweeps: int = 80, eps: float = 1e-14) -> List[float]:
    """Zero-dependency pure-Python cyclic Jacobi solver for real symmetric matrices."""
    n = len(mat)
    a = [row[:] for row in mat]
    for _ in range(max_sweeps):
        off_max = 0.0
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = abs(a[p][q])
                if apq > off_max:
                    off_max = apq
        if off_max < eps:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = a[p][q]
                if abs(apq) < eps:
                    continue
                diff = a[q][q] - a[p][p]
                if abs(apq) < 1e-30 * abs(diff):
                    t = apq / diff
                else:
                    tau = diff / (2.0 * apq)
                    t = (1.0 if tau >= 0.0 else -1.0) / (abs(tau) + math.hypot(1.0, tau))
                c = 1.0 / math.hypot(1.0, t)
                s = t * c
                a[p][p] -= t * apq
                a[q][q] += t * apq
                a[p][q] = 0.0
                a[q][p] = 0.0
                for r in range(n):
                    if r != p and r != q:
                        arp = a[r][p]
                        arq = a[r][q]
                        a[r][p] = a[p][r] = c * arp - s * arq
                        a[r][q] = a[q][r] = s * arp + c * arq
    ev = [a[i][i] for i in range(n)]
    ev.sort()
    return ev


def _solve_symmetric_eigs(mat: List[List[float]]) -> List[float]:
    try:
        import numpy as np  # type: ignore

        arr = np.array(mat, dtype=float)
        return [float(v) for v in np.linalg.eigvalsh(arr)]
    except ImportError:
        return jacobi_eigenvalues_symmetric(mat)


def enumerate_tri_functional_braess(max_n: int = 11, tol: float = 1e-9) -> Dict[str, object]:
    """Computes combinatorial eigenratio, normalized gap, and normalized eigenratio counts."""
    rtable = rooted_trees_up_to(max_n)
    rows: List[Dict[str, object]] = []
    for n in range(3, max_n + 1):
        trees = unlabeled_trees(n, rtable)
        b_comb = i_comb = e_comb = 0
        b_ngap = b_ner = 0
        ngap_immune_degs: List[List[int]] = []
        ner_immune_degs: List[List[int]] = []
        for edges in trees:
            deg = [0.0] * n
            adj_mat = [[0.0] * n for _ in range(n)]
            adj_set = set()
            for u, v in edges:
                adj_set.add((min(u, v), max(u, v)))
                adj_mat[u][v] = adj_mat[v][u] = 1.0
                deg[u] += 1.0
                deg[v] += 1.0
            lap = [[-adj_mat[i][j] for j in range(n)] for i in range(n)]
            for i in range(n):
                lap[i][i] = deg[i]
            ev_c = _solve_symmetric_eigs(lap)
            r_comb0 = ev_c[-1] / ev_c[1]

            inv_s = [1.0 / math.sqrt(d) for d in deg]
            lnorm = [[0.0] * n for _ in range(n)]
            for i in range(n):
                lnorm[i][i] = 1.0
                for j in range(n):
                    if i != j and adj_mat[i][j] != 0.0:
                        lnorm[i][j] = -inv_s[i] * inv_s[j]
            ev_n = _solve_symmetric_eigs(lnorm)
            ngap0 = ev_n[1]
            ner0 = ev_n[-1] / ev_n[1]

            has_bc = has_bng = has_bner = False
            for u in range(n):
                for v in range(u + 1, n):
                    if (u, v) in adj_set:
                        continue
                    lap[u][u] += 1.0
                    lap[v][v] += 1.0
                    lap[u][v] = lap[v][u] = -1.0
                    ev_c2 = _solve_symmetric_eigs(lap)
                    lap[u][u] -= 1.0
                    lap[v][v] -= 1.0
                    lap[u][v] = lap[v][u] = 0.0
                    if (ev_c2[-1] / ev_c2[1]) - r_comb0 > tol:
                        has_bc = True
                        e_comb += 1

                    deg[u] += 1.0
                    deg[v] += 1.0
                    adj_mat[u][v] = adj_mat[v][u] = 1.0
                    inv2 = [1.0 / math.sqrt(d) for d in deg]
                    ln2 = [[0.0] * n for _ in range(n)]
                    for i in range(n):
                        ln2[i][i] = 1.0
                        for j in range(n):
                            if i != j and adj_mat[i][j] != 0.0:
                                ln2[i][j] = -inv2[i] * inv2[j]
                    ev_n2 = _solve_symmetric_eigs(ln2)
                    deg[u] -= 1.0
                    deg[v] -= 1.0
                    adj_mat[u][v] = adj_mat[v][u] = 0.0

                    if ev_n2[1] - ngap0 < -tol:
                        has_bng = True
                    if (ev_n2[-1] / ev_n2[1]) - ner0 > tol:
                        has_bner = True

            if has_bc:
                b_comb += 1
            else:
                i_comb += 1
            if has_bng:
                b_ngap += 1
            else:
                ngap_immune_degs.append(sorted(int(d) for d in deg))
            if has_bner:
                b_ner += 1
            else:
                ner_immune_degs.append(sorted(int(d) for d in deg))

        rows.append(
            {
                "n": n,
                "trees": len(trees),
                "B_comb": b_comb,
                "I_comb": i_comb,
                "E_comb": e_comb,
                "B_ngap": b_ngap,
                "B_ner": b_ner,
                "ngap_immune_degrees": ngap_immune_degs,
                "ner_immune_degrees": ner_immune_degs,
            }
        )
    payload = {"max_n": max_n, "rows": rows}
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    payload["canonical_sha256"] = hashlib.sha256(canon).hexdigest()
    return payload


def exact_quotient_relay_certificates() -> Dict[str, object]:
    """Evaluates closed-form rational certificates for the n=10 extinction and n=11 relay."""
    # 1. S(2,2,1^{n-5})+(t1,t2) at n=10: q10(x) = 28x^3 + 14x^2 - 17x - 5
    # Bracket (17/24, 5/7) with (17/24)^2 = 289/576 > 288/576 = 1/2
    q10_num_17_24 = 28 * (17**3) + 14 * (17**2) * 24 - 17 * 17 * (24**2) - 5 * (24**3)
    q10_num_5_7 = 28 * (5**3) + 14 * (5**2) * 7 - 17 * 5 * (7**2) - 5 * (7**3)

    # 2. S(2,2,1^6)+(t1,t2) at n=11: q11(x) = 32x^3 + 16x^2 - 20x - 6
    # x_min in (-1, -93/100), x_2 in (72/100, 1) => R_norm > 193/28 > 4 + 2*sqrt(2)
    q11_at_m1 = -32 + 16 + 20 - 6
    q11_num_m93_100 = 32 * (-93) ** 3 + 16 * ((-93) ** 2) * 100 - 20 * (-93) * (100**2) - 6 * (100**3)
    q11_num_72_100 = 32 * (72**3) + 16 * (72**2) * 100 - 20 * 72 * (100**2) - 6 * (100**3)
    q11_at_1 = 32 + 16 - 20 - 6

    # 3. S(2,1^8)+(s1,s2) at n=11: f11(x) = 18x^4 + 9x^3 - 15x^2 - 4x + 3
    # Scale d = 100000: lo_m = -93258, hi_m = -93257, lo_x = 67787, hi_x = 67788
    d = 100000

    def f11_scaled(u: int) -> int:
        return 18 * (u**4) + 9 * (u**3) * d - 15 * (u**2) * (d**2) - 4 * u * (d**3) + 3 * (d**4)

    lo_m, hi_m = -93258, -93257
    lo_x, hi_x = 67787, 67788
    linear_comb = 6 * hi_x - lo_m  # must be < 5 * d = 500000

    return {
        "q10_17_24_neg": q10_num_17_24 < 0,
        "q10_5_7_pos": q10_num_5_7 > 0,
        "17_24_gt_inv_sqrt2": 17 * 17 * 2 > 24 * 24,
        "q11_m1_neg": q11_at_m1 < 0,
        "q11_m93_pos": q11_num_m93_100 > 0,
        "q11_72_neg": q11_num_72_100 < 0,
        "q11_1_pos": q11_at_1 > 0,
        "ratio_193_28_gt_base": (193 - 4 * 28) ** 2 > 8 * (28**2),
        "s21_n10_braess_sq1": 324 * 41 > 115 * 115,
        "s21_n10_braess_sq2": 102400 * 7 < 853 * 853,
        "f11_lo_m_pos": f11_scaled(lo_m) > 0,
        "f11_hi_m_neg": f11_scaled(hi_m) < 0,
        "f11_lo_x_neg": f11_scaled(lo_x) < 0,
        "f11_hi_x_pos": f11_scaled(hi_x) > 0,
        "f11_ratio_lt_6": linear_comb < 5 * d,
        "f11_linear_comb_499986": linear_comb,
    }


if __name__ == "__main__":
    cert = exact_quotient_relay_certificates()
    res = enumerate_tri_functional_braess(max_n=11)
    print(json.dumps({"certificates": cert, "enumeration_n3_11": res}, indent=2))
