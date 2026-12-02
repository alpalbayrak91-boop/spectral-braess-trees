#!/usr/bin/env python3
"""Exact values for the smallest / notable examples (prints a markdown table, writes ../data/examples_exact.json).
Usage: python examples.py"""
import csv, gzip, json, os, sys
import networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qbraess import mbar_exact_sym, kemeny_exact
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "..", "data")

def H(G, n, kind):
    A = [[int(G.has_edge(i, j)) for j in range(n)] for i in range(n)]
    return A if kind == "A" else [[(sum(A[i]) if i == j else -A[i][j]) for j in range(n)] for i in range(n)]

def exact(g6, u, v):
    G = nx.from_graph6_bytes(g6.encode()); n = G.number_of_nodes()
    G1 = G.copy(); G1.add_edge(u, v)
    out = {"g6": g6, "n": n, "edges": sorted(G.edges()), "u": u, "v": v,
           "d": nx.shortest_path_length(G, u, v)}
    for k in "AL":
        M0, M1 = mbar_exact_sym(H(G, n, k)), mbar_exact_sym(H(G1, n, k))
        out["P%s" % k] = "%s -> %s" % (M0[u, v], M1[u, v])
    out["Kemeny"] = "%s -> %s" % (kemeny_exact(H(G, n, "A")), kemeny_exact(H(G1, n, "A")))
    return out

picks = []
# smallest non-tree graphs with an A- (resp. L-) Braess chord, n = 4
for kind in "AL":
    for n in (4, 5):
        for r in csv.DictReader(gzip.open(os.path.join(DATA, "graphs_n%02d.csv.gz" % n), "rt")):
            G = nx.from_graph6_bytes(r["g6"].encode())
            if not nx.is_tree(G) and r["s" + kind] == "1":
                picks.append(("kucuk_agac_olmayan_" + kind, r["g6"], int(r["u"]), int(r["v"]))); break
        else:
            continue
        break
# all Braess chords of the two 4-vertex trees
for r in csv.DictReader(gzip.open(os.path.join(DATA, "trees_n04.csv.gz"), "rt")):
    picks.append(("agac_n4", r["g6"], int(r["u"]), int(r["v"])))
st = json.load(open(os.path.join(DATA, "structure_trees.json")))
for k in ("LnotA", "AnotL", "A_and_sync"):
    e = st["first_examples"][k]; picks.append(("ilk_" + k, e["g6"], e["u"], e["v"]))
for k in ("A", "L"):
    e = st["max_relative_drop"][k][1]; picks.append(("en_buyuk_dusus_" + k, e[1], e[2], e[3]))
res = []
for tag, g6, u, v in picks:
    x = exact(g6, u, v); x["etiket"] = tag; res.append(x)
    print("| %s | %s | n=%d | %s | uv=(%d,%d) d=%d | A: %s | L: %s | K: %s |" % (
        tag, g6, x["n"], x["edges"], u, v, x["d"], x["PA"], x["PL"], x["Kemeny"]))
json.dump(res, open(os.path.join(DATA, "examples_exact.json"), "w"), indent=1)
