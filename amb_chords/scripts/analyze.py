#!/usr/bin/env python3
"""Aggregate the per-chord CSVs written by qbraess.py into tables (markdown + JSON).

Usage: python analyze.py trees 3 13      (or: graphs 3 8)
"""
import csv
import gzip
import json
import math
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")


def phi(a, b, c, d):
    """phi coefficient of 2x2 table [[a,b],[c,d]] (rows X=1/0, cols Y=1/0)."""
    den = math.sqrt((a + b) * (c + d) * (a + c) * (b + d))
    return (a * d - b * c) / den if den else float("nan")


def main():
    kind, n0, n1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    out = {}
    lines = []
    lines.append("| n | %s | kiriş | QB_A | oran_A | %s_A oranı | QB_L | oran_L | %s_L oranı | A∧L | eşit_A | eşit_L |"
                 % ("ağaç" if kind == "trees" else "çizge", "ağaç" if kind == "trees" else "çizge",
                    "ağaç" if kind == "trees" else "çizge"))
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    dist_tab = defaultdict(lambda: defaultdict(lambda: [0, 0, 0]))
    cross_all = Counter()
    sec_all = defaultdict(Counter)
    for n in range(n0, n1 + 1):
        path = os.path.join(DATA, "%s_n%02d.csv.gz" % (kind, n))
        if not os.path.exists(path):
            continue
        rows = list(csv.DictReader(gzip.open(path, "rt")))
        G = defaultdict(lambda: [False, False])
        cnt = Counter()
        cross = Counter()
        sec = defaultdict(Counter)
        for r in rows:
            sA, sL = int(r["sA"]), int(r["sL"])
            sy, ke = int(r["sync"]), int(r["kem"])
            d = int(r["d"])
            cnt["chords"] += 1
            cnt["A"] += sA == 1
            cnt["L"] += sL == 1
            cnt["AL"] += sA == 1 and sL == 1
            cnt["tieA"] += sA == 0
            cnt["tieL"] += sL == 0
            cnt["sync"] += sy == 1
            cnt["kem"] += ke == 1
            if sA == 1:
                G[r["g6"]][0] = True
            if sL == 1:
                G[r["g6"]][1] = True
            G.setdefault(r["g6"], [False, False])
            dist_tab[n][d][0] += 1
            dist_tab[n][d][1] += sA == 1
            dist_tab[n][d][2] += sL == 1
            key = (sA == 1, sL == 1, sy == 1, ke == 1)
            cross[key] += 1
            cross_all[key] += 1
            for H in ("A", "L"):
                s = int(r["s" + H])
                retup = float(r["ret%s1" % H]) > float(r["ret%s0" % H]) + 1e-12
                devup = float(r["dev%s1" % H]) > float(r["dev%s0" % H]) + 1e-12
                supdn = float(r["sup%s1" % H]) < float(r["sup%s0" % H]) - 1e-12
                for tag, val in (("retup", retup), ("devup", devup), ("supdn", supdn)):
                    sec[H][(tag, s == 1, val)] += 1
                    sec_all[H][(tag, s == 1, val)] += 1
        T = len(G)
        gA = sum(1 for x in G.values() if x[0])
        gL = sum(1 for x in G.values() if x[1])
        c = cnt["chords"]
        lines.append("| %d | %d | %d | %d | %.4f | %.4f | %d | %.4f | %.4f | %d | %d | %d |" % (
            n, T, c, cnt["A"], cnt["A"] / c, gA / T, cnt["L"], cnt["L"] / c, gL / T,
            cnt["AL"], cnt["tieA"], cnt["tieL"]))
        out[n] = {"graphs": T, "chords": c, "QB_A": cnt["A"], "QB_L": cnt["L"], "QB_AL": cnt["AL"],
                  "graphs_with_A": gA, "graphs_with_L": gL, "tie_A": cnt["tieA"], "tie_L": cnt["tieL"],
                  "sync_braess": cnt["sync"], "kemeny_braess": cnt["kem"],
                  "cross": {"%d%d%d%d" % tuple(map(int, k)): v for k, v in cross.items()},
                  "secondary": {H: {"%s|QB=%d|%d" % (k[0], k[1], k[2]): v for k, v in sec[H].items()}
                                for H in sec}}
    print("\n".join(lines))
    print()
    print("Uzaklığa göre (n: d -> toplam, QB_A oranı, QB_L oranı)")
    for n in sorted(dist_tab):
        print(n, {d: (v[0], round(v[1] / v[0], 3), round(v[2] / v[0], 3)) for d, v in sorted(dist_tab[n].items())})
    print()
    # association measures over all n
    def tab(i, j):
        a = sum(v for k, v in cross_all.items() if k[i] and k[j])
        b = sum(v for k, v in cross_all.items() if k[i] and not k[j])
        c_ = sum(v for k, v in cross_all.items() if not k[i] and k[j])
        d_ = sum(v for k, v in cross_all.items() if not k[i] and not k[j])
        return a, b, c_, d_
    names = ["QB_A", "QB_L", "sync", "kem"]
    assoc = {}
    for i in range(4):
        for j in range(i + 1, 4):
            a, b, c_, d_ = tab(i, j)
            assoc["%s~%s" % (names[i], names[j])] = {"11": a, "10": b, "01": c_, "00": d_,
                                                     "phi": round(phi(a, b, c_, d_), 4)}
    print("İlişki (tüm n birlikte):")
    for k, v in assoc.items():
        print(" ", k, v)
    print("İkincil ölçüler (tüm n): H, ölçü, QB, değer -> sayı")
    for H in sec_all:
        for k in sorted(sec_all[H]):
            print(" ", H, k, sec_all[H][k])
    json.dump({"per_n": out, "by_distance": {n: {d: v for d, v in dt.items()} for n, dt in dist_tab.items()},
               "association_all_n": assoc},
              open(os.path.join(DATA, "tables_%s.json" % kind), "w"), indent=1)


if __name__ == "__main__":
    main()
