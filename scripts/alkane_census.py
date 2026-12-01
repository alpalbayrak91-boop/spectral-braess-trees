#!/usr/bin/env python3
"""Table 3: normalized-Laplacian Braess census on trees with max degree <= 4 (alkane skeletons).
Braess chord: lambda_2(N(T+e)) < lambda_2(N(T)), N = I - D^{-1/2} A D^{-1/2}.
Chem-valid: Delta(T+e) <= 4.  Float pass (LAPACK) + exact Arb certification of every chord
with |d lambda_2| <= 1e-7 (eigenvalues of N are roots of the integer polynomial det(xD - L)).

"Max chem. drop" = max over chemically valid Braess chords of lambda_2(N(T)) - lambda_2(N(T+e))
(absolute drop, floating point).  Trees: networkx.nonisomorphic_trees filtered to Delta <= 4.

Usage: python scripts/alkane_census.py [NMAX=15] [--json out.json]
Requirements: numpy, networkx, python-flint.  License: MIT.
"""
import os, sys, json, time
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import networkx as nx
from flint import fmpq_mat, fmpq, fmpz_poly, arb, ctx
ctx.prec = 256
BAND = 1e-7

def alkane_trees(n):
    if n == 1:
        return [(1, [])]
    if n == 2:
        return [(2, [(0, 1)])]
    out = []
    for G in nx.nonisomorphic_trees(n):
        if max(d for _, d in G.degree()) <= 4:
            out.append((n, sorted((min(u, v), max(u, v)) for u, v in G.edges())))
    return out

def normlap(n, edges):
    A = np.zeros((n, n))
    for u, v in edges:
        A[u, v] = A[v, u] = 1
    d = A.sum(1)
    Dm = 1 / np.sqrt(d)
    return np.eye(n) - Dm[:, None] * A * Dm[None, :]

def rw_charpoly(n, edges):
    """integer polynomial with the same roots as N: charpoly of D^{-1} L (rational), denominators cleared"""
    deg = [0] * n
    for u, v in edges:
        deg[u] += 1; deg[v] += 1
    entries = []
    adj = set(edges) | set((v, u) for u, v in edges)
    for i in range(n):
        for j in range(n):
            if i == j:
                entries.append(fmpq(1))
            elif (i, j) in adj:
                entries.append(fmpq(-1, deg[i]))
            else:
                entries.append(fmpq(0))
    p = fmpq_mat(n, n, entries).charpoly()
    # clear denominators
    num = p.numer()
    return fmpz_poly([int(c) for c in num.coeffs()])

def sorted_real_roots(p):
    rts = []
    for z, m in p.complex_roots():
        assert z.imag.contains(0)
        rts.extend([z.real] * m)
    rts.sort(key=lambda t: float(t.mid()))
    return rts

def exact_l2(n, edges):
    r = sorted_real_roots(rw_charpoly(n, edges))
    assert r[0].contains(0) and not r[1].contains(0)
    return r[1], r

def main(nmax=15, json_out=None):
    rows = []
    t0 = time.time()
    unresolved = 0
    for n in range(1, nmax + 1):
        trees = alkane_trees(n)
        b_any = b_chem = e_any = e_chem = 0
        tot = 0; tot_chem = 0; maxdrop = 0.0; maxdrop_rel = 0.0; argmax = None
        immune = []
        band_cnt = 0; band_pos = 0
        for (nn, edges) in trees:
            if n < 3:
                immune.append(edges); continue
            deg = [0] * n
            for u, v in edges:
                deg[u] += 1; deg[v] += 1
            es = set(edges)
            l20 = np.linalg.eigvalsh(normlap(n, edges))[1]
            ex0 = None
            hb_any = hb_chem = False
            for u in range(n):
                for v in range(u + 1, n):
                    if (u, v) in es:
                        continue
                    tot += 1
                    chem = deg[u] <= 3 and deg[v] <= 3
                    tot_chem += chem
                    e2 = edges + [(u, v)]
                    l21 = np.linalg.eigvalsh(normlap(n, e2))[1]
                    diff = l21 - l20
                    if abs(diff) <= BAND:
                        band_cnt += 1
                        if ex0 is None:
                            ex0, _ = exact_l2(n, edges)
                        ex1, _ = exact_l2(n, e2)
                        dd = ex1 - ex0
                        if dd < 0:
                            isb = True; band_pos += 1
                        elif dd > 0:
                            isb = False
                        else:
                            # tie check: both equal iff same algebraic number -> overlapping tiny balls
                            # and gcd contains it; use gcd root isolation
                            p0 = rw_charpoly(n, edges); p1 = rw_charpoly(n, e2)
                            g = p0.gcd(p1)
                            ok = False
                            if g.degree() > 0:
                                for z, m in g.complex_roots():
                                    rz = z.real
                                    if rz.overlaps(ex0) and rz.overlaps(ex1):
                                        r0 = sorted_real_roots(p0); r1 = sorted_real_roots(p1)
                                        if sum(1 for x in r0 if x.overlaps(rz)) == sum(1 for x in r0 if x.overlaps(ex0)) and \
                                           all((not x.overlaps(rz)) or x.overlaps(ex0) for x in r0) and \
                                           all((not x.overlaps(rz)) or x.overlaps(ex1) for x in r1):
                                            ok = True
                            if not ok:
                                unresolved += 1
                            isb = False
                    else:
                        isb = diff < 0
                    if isb:
                        e_any += 1; hb_any = True
                        if chem:
                            e_chem += 1; hb_chem = True
                            if -diff > maxdrop:
                                maxdrop = -diff; argmax = (edges, (u, v))
                            maxdrop_rel = max(maxdrop_rel, -diff / l20)
            b_any += hb_any; b_chem += hb_chem
            if not hb_chem:
                immune.append(edges)
        rows.append({"n": n, "A000602": len(trees), "b_any": b_any, "b_chem": b_chem,
                     "chem_suscept_pct": round(100.0 * b_chem / len(trees), 2),
                     "e_any": e_any, "e_chem": e_chem, "total_chords": tot, "total_chem_chords": tot_chem,
                     "max_chem_drop": round(maxdrop, 6), "max_chem_drop_rel": round(maxdrop_rel, 6),
                     "argmax": argmax, "band_cnt": band_cnt, "band_pos": band_pos,
                     "immune_trees": immune if len(immune) <= 6 else len(immune)})
        print(json.dumps({k: rows[-1][k] for k in ["n", "A000602", "b_any", "b_chem", "chem_suscept_pct", "e_any", "e_chem", "total_chords", "total_chem_chords", "max_chem_drop", "max_chem_drop_rel", "band_cnt", "band_pos"]}), flush=True)
    out = {"rows": rows, "unresolved_ties": unresolved, "elapsed_s": round(time.time() - t0, 1),
           "total_trees": sum(r["A000602"] for r in rows), "total_chords": sum(r["total_chords"] for r in rows)}
    if json_out:
        json.dump(out, open(json_out, 'w'))
    print("TOTAL trees", out["total_trees"], "chords", out["total_chords"], "unresolved", unresolved, "elapsed", out["elapsed_s"])

if __name__ == "__main__":
    args = sys.argv[1:]
    jo = None
    if "--json" in args:
        i = args.index("--json")
        jo = args[i + 1]
        del args[i:i + 2]
    main(int(args[0]) if args else 15, jo)
