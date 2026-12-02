#!/usr/bin/env python3
"""Structural breakdown of quantum Braess chords on trees (reads ../data/trees_nXX.csv.gz).

Categories per chord uv in tree T:
  twin_leaves   u, v leaves with the same neighbour
  both_leaves   u, v leaves (any)
  auto_pair     some automorphism of T maps u to v (same orbit)
  path_ends     T is a path and uv joins its two ends
  tree type     path / star / spider (exactly one vertex of degree >= 3) / other
Also: smallest examples, largest relative decrease, A-vs-L disagreements.
Usage: python structure.py 3 12
"""
import csv
import gzip
import json
import os
import sys
from collections import defaultdict

import networkx as nx

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")


def ahu(G, r, parent=None):
    """AHU canonical string of the tree G rooted at r."""
    return "(" + "".join(sorted(ahu(G, c, r) for c in G[r] if c != parent)) + ")"


def orbits(G):
    """For a tree: u, v lie in the same automorphism orbit iff (G,u) and (G,v) are
    isomorphic as rooted trees, i.e. have the same AHU string."""
    return {v: ahu(G, v) for v in G}


def ttype(G):
    deg = [d for _, d in G.degree()]
    big = sum(1 for d in deg if d >= 3)
    if big == 0:
        return "path"
    if max(deg) == len(deg) - 1:
        return "star"
    if big == 1:
        return "spider"
    return "other"


def main():
    n0, n1 = int(sys.argv[1]), int(sys.argv[2])
    cat = defaultdict(lambda: [0, 0, 0])  # total, QB_A, QB_L
    examples = {}
    maxdrop = {"A": (0, None), "L": (0, None)}
    disagree = []
    cache = {}
    for n in range(n0, n1 + 1):
        path = os.path.join(DATA, "trees_n%02d.csv.gz" % n)
        if not os.path.exists(path):
            continue
        for r in csv.DictReader(gzip.open(path, "rt")):
            g6 = r["g6"]
            if g6 not in cache:
                G = nx.from_graph6_bytes(g6.encode())
                cache = {g6: (G, orbits(G), ttype(G))}
            G, orb, tt = cache[g6]
            u, v = int(r["u"]), int(r["v"])
            sA, sL = int(r["sA"]) == 1, int(r["sL"]) == 1
            du, dv = G.degree(u), G.degree(v)
            keys = ["all", "type=" + tt, "d=%s" % r["d"]]
            if du == 1 and dv == 1:
                keys.append("both_leaves")
                if set(G[u]) == set(G[v]):
                    keys.append("twin_leaves")
                else:
                    keys.append("both_leaves_nontwin")
            elif du == 1 or dv == 1:
                keys.append("one_leaf")
            else:
                keys.append("no_leaf")
            keys.append("auto_pair" if orb[u] == orb[v] else "non_auto_pair")
            if tt == "path" and du == 1 and dv == 1:
                keys.append("path_ends")
            for k in keys:
                c = cat[(n, k)]
                c[0] += 1
                c[1] += sA
                c[2] += sL
                c = cat[("ALL", k)]
                c[0] += 1
                c[1] += sA
                c[2] += sL
            for H, s in (("A", sA), ("L", sL)):
                p0, p1 = float(r["P%s0" % H]), float(r["P%s1" % H])
                if s and p0 > 0 and (p0 - p1) / p0 > maxdrop[H][0]:
                    maxdrop[H] = ((p0 - p1) / p0, (n, g6, u, v, p0, p1, r["d"]))
            for k in ("A", "L", "AnotL", "LnotA", "A_and_not_sync", "A_and_sync"):
                ok = {"A": sA, "L": sL, "AnotL": sA and not sL, "LnotA": sL and not sA,
                      "A_and_not_sync": sA and int(r["sync"]) != 1,
                      "A_and_sync": sA and int(r["sync"]) == 1}[k]
                if ok and k not in examples:
                    examples[k] = {"n": n, "g6": g6, "edges": sorted(G.edges()), "u": u, "v": v, "d": r["d"],
                                   "PA0": r["PA0"], "PA1": r["PA1"], "PL0": r["PL0"], "PL1": r["PL1"],
                                   "sync": r["sync"], "kem": r["kem"]}
            if sA != sL and len(disagree) < 5:
                disagree.append((n, g6, u, v, r["sA"], r["sL"]))
    keys_order = ["all", "type=path", "type=star", "type=spider", "type=other", "both_leaves", "twin_leaves",
                  "both_leaves_nontwin", "one_leaf", "no_leaf", "auto_pair", "non_auto_pair", "path_ends"]
    print("Kategori (tüm n birlikte): toplam, QB_A oranı, QB_L oranı")
    for k in keys_order:
        c = cat[("ALL", k)]
        if c[0]:
            print("  %-22s %7d  %.4f  %.4f" % (k, c[0], c[1] / c[0], c[2] / c[0]))
    print("En büyük göreli düşüş:", maxdrop)
    print("İlk örnekler:")
    for k, e in examples.items():
        print(" ", k, e)
    out = {"categories_all_n": {k: cat[("ALL", k)] for k in keys_order},
           "categories_by_n": {"%s|%s" % (n, k): v for (n, k), v in cat.items() if n != "ALL"},
           "max_relative_drop": maxdrop, "first_examples": examples}
    json.dump(out, open(os.path.join(DATA, "structure_trees.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
