#!/usr/bin/env python3
"""Small exact examples for the preprint (makale/): twin leaves and twin arms.

For every tree with n <= NMAX vertices (nauty-gentreeg), every pair of leaves that are
ends of two equal-length pendant paths hanging from a common vertex w (twin arms of
length m; m = 1 means twin leaves) is examined.  With H = L (combinatorial Laplacian) we
compute exactly (python-flint, rational arithmetic):
    Mbar_T(u,v), Mbar_{T+uv}(u,v), Delta = after - before,
and for m = 1 also E_1(u,u), E_3(u,u) (exact eigenprojections at the integer eigenvalues
1 and 3), and check the identity Delta = (E_1(u,u) - 1/2) - E_3(u,u) exactly.
Output: ../makale/ornekler.json and a short printout.  Cheap (n <= 8: seconds).
Usage: nice -n 19 <venv>/python makale_ornekler.py [NMAX]
"""
import json
import os
import subprocess
import sys

import networkx as nx
from flint import fmpq, fmpq_mat, fmpz_mat

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from qbraess import mbar_exact_sym  # noqa: E402

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 8


def lap(G, n):
    L = [[0] * n for _ in range(n)]
    for a, b in G.edges():
        L[a][b] = L[b][a] = -1
        L[a][a] += 1
        L[b][b] += 1
    return L


def eigproj_diag(L, theta, u):
    """E_theta(u,u) exactly, theta an integer (0 if theta is not an eigenvalue)."""
    n = len(L)
    M = fmpz_mat([[L[i][j] - (theta if i == j else 0) for j in range(n)] for i in range(n)])
    X, d = M.nullspace()
    if d == 0:
        return fmpq(0)
    B = fmpq_mat(fmpz_mat([[X[i, c] for c in range(d)] for i in range(n)]))
    P = B * (B.transpose() * B).inv() * B.transpose()
    return P[u, u]


def arms(G):
    """Yield (u, v, w, m): u, v leaves ending equal pendant paths of length m from w."""
    leaves = [x for x in G if G.degree(x) == 1]
    foot = {}
    for x in leaves:
        prev, cur, m = None, x, 0
        while True:
            nb = [y for y in G[cur] if y != prev]
            prev, cur, m = cur, nb[0], m + 1
            if G.degree(cur) != 2:
                break
        foot[x] = (cur, m)
    for i, a in enumerate(leaves):
        for b in leaves[i + 1:]:
            if foot[a][0] == foot[b][0] and foot[a][1] == foot[b][1]:
                yield a, b, foot[a][0], foot[a][1]


def main():
    out = []
    bad = 0
    for n in range(3, NMAX + 1):
        g6s = subprocess.run(["nauty-gentreeg", "-q", str(n)], capture_output=True,
                             check=True).stdout.split()
        for g6 in g6s:
            G = nx.from_sparse6_bytes(g6) if g6.startswith(b":") else nx.from_graph6_bytes(g6)
            g6 = nx.to_graph6_bytes(G, header=False).strip()
            L = lap(G, n)
            M0 = None
            cand = list(arms(G))
            if n == 3:  # P_3: the walk in arms() runs through the degree-2 middle vertex
                leaves = [x for x in G if G.degree(x) == 1]
                cand = [(leaves[0], leaves[1], next(iter(G[leaves[0]])), 1)]
            for u, v, w, m in cand:
                if G.has_edge(u, v):
                    continue
                if M0 is None:
                    M0 = mbar_exact_sym(L)
                G1 = G.copy()
                G1.add_edge(u, v)
                M1 = mbar_exact_sym(lap(G1, n))
                before, after = M0[u, v], M1[u, v]
                rec = {"n": n, "g6": g6.decode(), "edges": sorted(map(list, G.edges())),
                       "u": u, "v": v, "w": w, "m": m, "before": str(before),
                       "after": str(after), "delta": str(after - before)}
                if m == 1:
                    e1, e3 = eigproj_diag(L, 1, u), eigproj_diag(L, 3, u)
                    rec["E1uu"], rec["E3uu"] = str(e1), str(e3)
                    if (e1 - fmpq(1, 2)) - e3 != after - before:
                        bad += 1
                out.append(rec)
    json.dump({"nmax": NMAX, "identity_violations_m1": bad, "records": out},
              open(os.path.join(HERE, "..", "paper", "ornekler.json"), "w"), indent=1)
    print("records", len(out), "identity violations (m=1):", bad)
    # first examples of each kind
    seen = set()
    for r in out:
        d = fmpq(r["delta"]) if "/" not in r["delta"] else fmpq(*map(int, r["delta"].split("/")))
        kind = (r["m"], "drop" if d < 0 else ("tie" if d == 0 else "up"))
        if kind not in seen:
            seen.add(kind)
            print(kind, r)


if __name__ == "__main__":
    main()
