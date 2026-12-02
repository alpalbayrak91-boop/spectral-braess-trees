#!/usr/bin/env python3
"""Twin-arm classification of the Laplacian ties (sL == 0) in a tree census CSV.

Structure test only (no eigenvalues): the classifier twin_arm() of hakem/hakem_ikiz.py,
copied verbatim: u, v are leaves at even distance 2m and every interior vertex of the
u-v path except the middle one has degree 2.
Usage: nice -n 19 python esitlik_ikizkol_n15.py [n]   ->  ../data/esitlik_ikizkol_nXX.txt
"""
import csv, gzip, os, sys
from collections import Counter
import networkx as nx

HERE = os.path.dirname(os.path.abspath(__file__))
n = int(sys.argv[1]) if len(sys.argv) > 1 else 15


def twin_arm(G, u, v):
    if G.degree(u) != 1 or G.degree(v) != 1:
        return 0
    p = nx.shortest_path(G, u, v); d = len(p) - 1
    if d % 2:
        return 0
    m = d // 2
    for i, x in enumerate(p[1:-1], start=1):
        if i != m and G.degree(x) != 2:
            return 0
    return m


st = Counter(); cache = {}
for r in csv.DictReader(gzip.open(os.path.join(HERE, "..", "data", "trees_n%02d.csv.gz" % n), "rt")):
    if int(r["sL"]) != 0:
        continue
    g6 = r["g6"]
    if g6 not in cache:
        cache = {g6: nx.from_graph6_bytes(g6.encode())}
    m = twin_arm(cache[g6], int(r["u"]), int(r["v"]))
    st["ties"] += 1
    st["twin_arm" if m else "not_twin_arm"] += 1
    if m:
        st["m=%d" % m] += 1
out = "n=%d L-ties=%d twin_arm=%d not_twin_arm=%d by_m=%s\n" % (
    n, st["ties"], st["twin_arm"], st["not_twin_arm"],
    {k: v for k, v in sorted(st.items()) if k.startswith("m=")})
open(os.path.join(HERE, "..", "data", "esitlik_ikizkol_n%02d.txt" % n), "w").write(out)
print(out, end="")
