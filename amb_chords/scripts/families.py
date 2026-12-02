#!/usr/bin/env python3
"""Exact Pbar values for structured families (star, path, double star / twin leaves).

Prints exact rationals Mbar_G(u,v) and Mbar_{G+uv}(u,v) for H = A and H = L.
Usage: python families.py [kmax]
"""
import json
import os
import sys

import networkx as nx

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qbraess import mbar_exact  # noqa: E402


def H_of(G, n, kind):
    A = [[1 if G.has_edge(i, j) else 0 for j in range(n)] for i in range(n)]
    if kind == "A":
        return A
    return [[(sum(A[i]) if i == j else -A[i][j]) for j in range(n)] for i in range(n)]


def pair(G, u, v):
    n = G.number_of_nodes()
    out = {}
    for kind in ("A", "L"):
        M0 = mbar_exact(H_of(G, n, kind))
        G1 = G.copy()
        G1.add_edge(u, v)
        M1 = mbar_exact(H_of(G1, n, kind))
        out[kind] = (str(M0[u, v]), str(M1[u, v]), "BRAESS" if M1[u, v] < M0[u, v] else
                     ("tie" if M1[u, v] == M0[u, v] else "up"))
    return out


def main():
    kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    res = {"star_leaf_leaf": {}, "path_end_end": {}, "path_all": {}}
    for k in range(2, kmax + 1):
        G = nx.star_graph(k)  # centre 0, leaves 1..k
        res["star_leaf_leaf"][k] = pair(G, 1, 2)
        print("star K1,%d leaf-leaf" % k, res["star_leaf_leaf"][k], flush=True)
    for n in range(3, kmax + 2):
        G = nx.path_graph(n)
        res["path_end_end"][n] = pair(G, 0, n - 1)
        print("path P%d end-end" % n, res["path_end_end"][n], flush=True)
    for n in range(4, min(kmax + 2, 10)):
        G = nx.path_graph(n)
        cnt = {"A": 0, "L": 0, "tot": 0}
        for u in range(n):
            for v in range(u + 2, n):
                r = pair(G, u, v)
                cnt["tot"] += 1
                for kind in ("A", "L"):
                    cnt[kind] += r[kind][2] == "BRAESS"
        res["path_all"][n] = cnt
        print("path P%d all chords" % n, cnt, flush=True)
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(res, open(os.path.join(here, "..", "data", "families_exact.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
