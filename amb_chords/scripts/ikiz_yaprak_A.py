#!/usr/bin/env python3
"""Exact sign of Delta_A for every twin-leaf chord (two leaves, common neighbour) in all
trees with 4 <= n <= NMAX (python-flint, exact rational Mbar).  Shows that for H = A
twin-leaf chords can be AMB chords also when 3 does not divide n.
Usage: nice -n 19 <venv>/python ikiz_yaprak_A.py [NMAX]  ->  ../data/ikiz_yaprak_A.txt
"""
import os, subprocess, sys
from collections import Counter
import networkx as nx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from qbraess import mbar_exact_sym  # noqa: E402

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 8
c = Counter()
for n in range(4, NMAX + 1):
    for g6 in subprocess.run(["nauty-gentreeg", "-q", str(n)], capture_output=True, check=True).stdout.split():
        G = nx.from_sparse6_bytes(g6) if g6.startswith(b":") else nx.from_graph6_bytes(g6)
        A = nx.to_numpy_array(G, nodelist=range(n)).astype(int).tolist()
        leaves = [x for x in G if G.degree(x) == 1]
        M0 = None
        for i, a in enumerate(leaves):
            for b in leaves[i + 1:]:
                if next(iter(G[a])) != next(iter(G[b])):
                    continue
                if M0 is None:
                    M0 = mbar_exact_sym(A)
                A1 = [r[:] for r in A]
                A1[a][b] = A1[b][a] = 1
                d = mbar_exact_sym(A1)[a, b] - M0[a, b]
                c[(n, "AMB" if d < 0 else ("tie" if d == 0 else "up"))] += 1
lines = ["n=%d twin-leaf chords=%d AMB_A=%d tie_A=%d up_A=%d" % (
    n, sum(v for (k, _), v in c.items() if k == n), c[(n, "AMB")], c[(n, "tie")], c[(n, "up")])
    for n in range(4, NMAX + 1)]
open(os.path.join(HERE, "..", "data", "ikiz_yaprak_A.txt"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
