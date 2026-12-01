"""Floating-point enumeration of the eigenratio Braess paradox on unlabeled trees, 3 <= n <= 12.

Pure Python 3 (standard library only): AHU tree generation, cyclic Jacobi eigensolver, rank-one
secular equation, and the two-pole sufficient certificate of Proposition 3.1 of the paper.
This script is a floating-point cross-check (threshold 1e-8 on dQ), not an exact
certification; exact certification of near-ties is done by scripts/certify_census.py.
License: MIT (see LICENSE).
"""

import json
import math
import time
from collections import deque

A000055 = {1: 1, 2: 1, 3: 1, 4: 2, 5: 3, 6: 6, 7: 11, 8: 23, 9: 47, 10: 106, 11: 235, 12: 551}


def ahu_code(adj, root, parent=-1):
    codes = [ahu_code(adj, nb, root) for nb in adj[root] if nb != parent]
    codes.sort()
    return "(" + "".join(codes) + ")"


def tree_centers(adj, n):
    if n <= 2:
        return list(range(n))
    deg = [len(adj[i]) for i in range(n)]
    leaves = [i for i in range(n) if deg[i] == 1]
    rem = n
    while rem > 2:
        rem -= len(leaves)
        new_leaves = []
        for u in leaves:
            for v in adj[u]:
                deg[v] -= 1
                if deg[v] == 1:
                    new_leaves.append(v)
        leaves = new_leaves
    return leaves


def canonical_tree_id(edges, n):
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    return min(ahu_code(adj, c) for c in tree_centers(adj, n))


def generate_unlabeled_trees(max_n):
    trees_by_n = {1: [[]], 2: [[(0, 1)]]}
    for n in range(3, max_n + 1):
        seen = {}
        for prev_edges in trees_by_n[n - 1]:
            for u in range(n - 1):
                ne = prev_edges + [(u, n - 1)]
                cid = canonical_tree_id(ne, n)
                if cid not in seen:
                    seen[cid] = ne
        trees_by_n[n] = list(seen.values())
    return trees_by_n


def laplacian_float(edges, n):
    L = [[0.0] * n for _ in range(n)]
    for u, v in edges:
        L[u][u] += 1.0
        L[v][v] += 1.0
        L[u][v] -= 1.0
        L[v][u] -= 1.0
    return L


def jacobi_eigh(A, tol=1e-13, max_sweeps=80):
    n = len(A)
    M = [row[:] for row in A]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(max_sweeps):
        max_off = 0.0
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = M[p][q]
                if abs(apq) > max_off:
                    max_off = abs(apq)
                if abs(apq) > tol:
                    app, aqq = M[p][p], M[q][q]
                    tau = (aqq - app) / (2.0 * apq)
                    t = (
                        1.0 / (tau + math.sqrt(1.0 + tau * tau))
                        if tau >= 0.0
                        else -1.0 / (-tau + math.sqrt(1.0 + tau * tau))
                    )
                    c = 1.0 / math.sqrt(1.0 + t * t)
                    s = t * c
                    M[p][p] = app - t * apq
                    M[q][q] = aqq + t * apq
                    M[p][q] = M[q][p] = 0.0
                    for r in range(n):
                        if r != p and r != q:
                            arp, arq = M[r][p], M[r][q]
                            M[r][p] = M[p][r] = c * arp - s * arq
                            M[r][q] = M[q][r] = s * arp + c * arq
                    for r in range(n):
                        vrp, vrq = V[r][p], V[r][q]
                        V[r][p] = c * vrp - s * vrq
                        V[r][q] = s * vrp + c * vrq
        if max_off <= tol:
            break
    pairs = sorted(((M[i][i], [V[r][i] for r in range(n)]) for i in range(n)), key=lambda x: x[0])
    return [p[0] for p in pairs], [p[1] for p in pairs]


def rank1_l2_ln(vals, vecs, u, v):
    """Exact lambda_2 and lambda_n of L0 + (e_u - e_v)(e_u - e_v)^T via Golub-BNS secular equation."""
    groups = []
    for k in range(1, len(vals)):
        lam = vals[k]
        wk = vecs[k][u] - vecs[k][v]
        w2 = wk * wk
        if groups and abs(lam - groups[-1][0]) < 1e-9:
            groups[-1][1] += w2
            groups[-1][2] += 1
        else:
            groups.append([lam, w2, 1])
    poles = []
    deflated = []
    for lam, w2, mult in groups:
        if w2 > 1e-22:
            poles.append((lam, w2))
            for _ in range(mult - 1):
                deflated.append(lam)
        else:
            for _ in range(mult):
                deflated.append(lam)
    m = len(poles)
    if m == 0:
        return vals[1], vals[-1]

    def bisect_root(lo, hi):
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            s = 1.0
            for lam, w2 in poles:
                s += w2 / (lam - mid)
            if s < 0.0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    tot_w2 = sum(w2 for _, w2 in poles)
    top_sec = bisect_root(poles[-1][0], poles[-1][0] + tot_w2 + 1e-9)
    ln1 = top_sec
    if deflated and deflated[-1] > ln1:
        ln1 = deflated[-1]
    low_sec = bisect_root(poles[0][0], poles[1][0]) if m >= 2 else top_sec
    l2_1 = low_sec
    if deflated and deflated[0] < l2_1:
        l2_1 = deflated[0]
    return l2_1, ln1


def weyl_jensen_certificate(vals, vecs, u, v, tol=1e-8):
    """Two-pole secular bounds of Proposition 3.1 (sign-corrected version).

    Group the nonzero eigenvalues of L0 into distinct values nu_2 < ... < nu_m with weights
    W_j = squared norm of the projection of b = e_u - e_v onto the nu_j-eigenspace
    (sum_j W_j = 2).  Returns (l2_hat, ln_hat) with
        lambda_2(L0 + b b^T) <= l2_hat   and   lambda_n(L0 + b b^T) >= ln_hat:
      l2_hat = smaller root of (x - nu_2)(x - nu_m) - W_2 (x - nu_m) - W_m (x - nu_2)
               (= nu_2 if nu_2 is multiple or W_2 = 0, by interlacing);
      ln_hat = larger root of (x - nu_2)(x - nu_m) - (W - W_m)(x - nu_m) - W_m (x - nu_2),
               W = sum_j W_j (= nu_m if W_m = 0).
    If ln(L0) * l2_hat < ln_hat * l2(L0) then Q(T + e) > Q(T).
    """
    groups = []  # [nu, W, multiplicity]
    for k in range(1, len(vals)):
        wk = (vecs[k][u] - vecs[k][v]) ** 2
        if groups and abs(vals[k] - groups[-1][0]) < tol:
            groups[-1][1] += wk
            groups[-1][2] += 1
        else:
            groups.append([vals[k], wk, 1])
    nu2, W2, m2 = groups[0]
    num, Wm, _mm = groups[-1]
    W = sum(g[1] for g in groups)
    if len(groups) == 1:
        return nu2, num
    if m2 >= 2 or W2 < 1e-14:
        l2_hat = nu2
    else:
        def h2(x):
            return (x - nu2) * (x - num) - W2 * (x - num) - Wm * (x - nu2)
        lo, hi = nu2, num  # h2(lo) > 0 >= h2(hi); smaller root in (lo, hi]
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if h2(mid) > 0.0:
                lo = mid
            else:
                hi = mid
        l2_hat = min(hi, groups[1][0])
    if Wm < 1e-14:
        ln_hat = num
    else:
        def hn(x):
            return (x - nu2) * (x - num) - (W - Wm) * (x - num) - Wm * (x - nu2)
        lo, hi = num, num + W  # hn(lo) < 0 <= hn(hi); larger root in (lo, hi]
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if hn(mid) < 0.0:
                lo = mid
            else:
                hi = mid
        ln_hat = lo
    return l2_hat, ln_hat


def bfs_dist(edges, n, src, dst):
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    q = deque([(src, 0)])
    vis = {src}
    while q:
        u, d = q.popleft()
        if u == dst:
            return d
        for nb in adj[u]:
            if nb not in vis:
                vis.add(nb)
                q.append((nb, d + 1))
    return -1


def run_n12_audit():
    t0 = time.time()
    trees_by_n = generate_unlabeled_trees(12)
    for n in range(1, 13):
        assert len(trees_by_n[n]) == A000055[n]
    results = []
    bound_violations = 0
    total_checked_bounds = 0
    for n in range(3, 13):
        B = I = B_e = tot_e = ties = 0
        max_tie = 0.0
        min_pos = 1e9
        max_inc = 0.0
        by_dist = {}
        wp_tp = wp_fp = wp_tn = wp_fn = 0
        s1_tp = s1_fp = s1_tn = s1_fn = 0
        for edges in trees_by_n[n]:
            edge_set = set((min(u, v), max(u, v)) for u, v in edges)
            L0 = laplacian_float(edges, n)
            vals0, vecs0 = jacobi_eigh(L0)
            l2, l3, ln = vals0[1], vals0[2], vals0[-1]
            Q0 = ln / l2
            v2, vn = vecs0[1], vecs0[-1]
            is_simple = (l3 - l2 > 1e-8) and (ln - vals0[-2] > 1e-8)
            has_b = False
            for u in range(n):
                for v in range(u + 1, n):
                    if (u, v) in edge_set:
                        continue
                    tot_e += 1
                    d_uv = bfs_dist(edges, n, u, v)
                    by_dist.setdefault(d_uv, [0, 0])
                    by_dist[d_uv][1] += 1
                    l2_1, ln_1 = rank1_l2_ln(vals0, vecs0, u, v)
                    Q1 = ln_1 / l2_1
                    diff = Q1 - Q0
                    if abs(diff) <= 1e-8:
                        ties += 1
                        max_tie = max(max_tie, abs(diff))
                    is_b = diff > 1e-8
                    if is_b:
                        has_b = True
                        B_e += 1
                        by_dist[d_uv][0] += 1
                        min_pos = min(min_pos, diff)
                        max_inc = max(max_inc, diff / Q0)
                    if is_simple:
                        s1 = ((vn[u] - vn[v]) ** 2) / ln - ((v2[u] - v2[v]) ** 2) / l2
                        pred1 = s1 > 1e-10
                        if pred1 and is_b: s1_tp += 1
                        elif pred1 and not is_b: s1_fp += 1
                        elif not pred1 and not is_b: s1_tn += 1
                        else: s1_fn += 1
                    l2_hat, ln_hat = weyl_jensen_certificate(vals0, vecs0, u, v)
                    total_checked_bounds += 1
                    if l2_hat < l2_1 - 1e-8 or ln_hat > ln_1 + 1e-8 or (ln_hat / l2_hat) > Q1 + 1e-7:
                        bound_violations += 1
                    pred_w = (ln_hat / l2_hat) - Q0 > 1e-8
                    if pred_w and is_b: wp_tp += 1
                    elif pred_w and not is_b: wp_fp += 1
                    elif not pred_w and not is_b: wp_tn += 1
                    else: wp_fn += 1
            if has_b: B += 1
            else: I += 1
        results.append({
            "n": n, "T": len(trees_by_n[n]), "B": B, "I": I,
            "B_edges": B_e, "tot_edges": tot_e, "ties": ties,
            "max_tie": max_tie, "min_pos": None if min_pos == 1e9 else round(min_pos, 8),
            "max_inc_pct": round(100.0 * max_inc, 4),
            "s1": [s1_tp, s1_fp, s1_tn, s1_fn],
            "wp": [wp_tp, wp_fp, wp_tn, wp_fn],
            "by_dist": by_dist,
        })

    max_jacobi_err = 0.0
    jacobi_mismatches = 0
    checked = 0
    for tidx in range(0, 551, 11):
        edges = trees_by_n[12][tidx]
        es = set((min(u, v), max(u, v)) for u, v in edges)
        L0 = laplacian_float(edges, 12)
        vals0, vecs0 = jacobi_eigh(L0)
        for u in range(12):
            for v in range(u + 1, 12):
                if (u, v) not in es:
                    l2_s, ln_s = rank1_l2_ln(vals0, vecs0, u, v)
                    L1 = [row[:] for row in L0]
                    L1[u][u] += 1.0; L1[v][v] += 1.0; L1[u][v] -= 1.0; L1[v][u] -= 1.0
                    vals1, _ = jacobi_eigh(L1)
                    err = max(abs(l2_s - vals1[1]), abs(ln_s - vals1[-1]))
                    max_jacobi_err = max(max_jacobi_err, err)
                    if err > 1e-9:
                        jacobi_mismatches += 1
                    checked += 1
                    break
            else:
                continue
            break

    assert bound_violations == 0, f"Weyl-Jensen bound violated {bound_violations} times!"
    assert jacobi_mismatches == 0, f"Jacobi mismatch count = {jacobi_mismatches}"
    return {
        "elapsed_s": round(time.time() - t0, 2),
        "B_3_12": [r["B"] for r in results],
        "I_3_12": [r["I"] for r in results],
        "B_edges_3_12": [r["B_edges"] for r in results],
        "weyl_jensen_bounds_checked": total_checked_bounds,
        "weyl_jensen_bound_violations": bound_violations,
        "jacobi_crosscheck": {"checked": checked, "mismatches": jacobi_mismatches, "max_err": max_jacobi_err},
        "n12": results[-1],
        "summary": results,
    }


if __name__ == "__main__":
    out = run_n12_audit()
    print("B_3_12:", out["B_3_12"])
    print("I_3_12:", out["I_3_12"])
    print("B_edges_3_12:", out["B_edges_3_12"])
    print("WEYL_JENSEN_BOUNDS:", out["weyl_jensen_bounds_checked"], "violations=", out["weyl_jensen_bound_violations"])
    print("JACOBI_CROSSCHECK:", json.dumps(out["jacobi_crosscheck"]))
    print("N12:", json.dumps(out["n12"]))
    print("ELAPSED_S:", out["elapsed_s"])
