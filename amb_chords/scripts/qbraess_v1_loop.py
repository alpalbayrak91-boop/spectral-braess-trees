#!/usr/bin/env python3
"""Quantum Braess census: does adding a chord e = uv lower the time-averaged CTQW
transfer probability between its own endpoints?

For a graph G with Hamiltonian H (H = A adjacency, or H = L combinatorial Laplacian),
spectral decomposition H = sum_k theta_k E_k, the average mixing matrix is
    Mbar(G) = sum_k E_k o E_k          (Godsil 2013; Schur square of the idempotents)
and Pbar(u -> v) = Mbar_{uv} = lim_T (1/T) int_0^T |<v| e^{-itH} |u>|^2 dt.
Mbar has rational entries (Godsil), so ties are meaningful.

Chord e = uv (u, v non-adjacent, G connected) is a QUANTUM BRAESS chord for H if
    Mbar_{G+e}(u, v) < Mbar_G(u, v).

Secondary quantities per chord (before -> after):
    ret   = Mbar(u,u) + Mbar(v,v)        (localisation at the endpoints)
    dev   = ||Mbar - J/n||_F^2            (global distance from uniform average mixing)
    sup   = sum_k |(E_k)_{uv}|            (upper bound on sup_t |U(t)_{uv}|, float only)
Classical labels for the same chord:
    sync  = sign of dQ, Q = lambda_n(L)/lambda_2(L)   (synchronisation Braess iff dQ > 0;
            near-ties certified with the routine of spectral-braess-trees/certify_census.py)
    kem   = sign of dK, K = Kemeny constant of the simple random walk (Kemeny-Braess iff dK > 0)

Numerics.  Float pass: numpy eigh, eigenvalues clustered with absolute tolerance CLTOL;
the smallest gap between clusters and the largest spread inside a cluster are reported
(the clustering is trustworthy when gap >> CLTOL >> spread).  Exact pass (python-flint):
Mbar is computed as the orthogonal projection onto the commutant {X : XH = HX},
restricted to diagonal matrices (Coutinho-Godsil-Guo-Zhan): with B an integer basis of
the commutant (vec form), Bd its rows at diagonal positions, Mbar = Bd (B^T B)^{-1} Bd^T,
exactly in Q.  Every chord with |dPbar| <= BAND (A or L) goes through the exact pass;
with --exact-upto N every chord on n <= N vertices does, and float/exact agreement is
asserted.  Kemeny near-ties (|dK| <= 1e-9) are decided exactly via tr((I-P+Pi)^{-1}) - 1.

Usage:
    python qbraess.py trees 3 13 --exact-upto 9
    python qbraess.py graphs 3 8 --exact-upto 6
Output: ../data/{trees,graphs}_n{n}.csv.gz (one row per chord) and ../data/summary_{kind}.json
"""
import argparse
import csv
import gzip
import json
import os
import subprocess
import sys
import time
from collections import deque

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import networkx as nx  # noqa: E402
import numpy as np  # noqa: E402
from flint import fmpq, fmpq_mat, fmpz_mat  # noqa: E402

REPO = os.environ.get("BRAESS_REPO", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import certify_census as cc  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")
CLTOL = 1e-7
BAND = 1e-9
STATS = {"min_gap": np.inf, "max_spread": 0.0}


# ----------------------------------------------------------------------------- generation
def gen(kind, n):
    if kind == "trees":
        cmd = ["nauty-gentreeg", "-q", str(n)]
    else:
        cmd = ["nauty-geng", "-cq", str(n)]
    out = subprocess.run(cmd, capture_output=True, check=True).stdout
    for line in out.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(b":"):
            G = nx.from_sparse6_bytes(line)
        else:
            G = nx.from_graph6_bytes(line)
        yield nx.to_graph6_bytes(G, header=False).strip().decode(), G


def distances(G, n):
    D = np.full((n, n), -1, dtype=np.int64)
    for s, dd in nx.all_pairs_shortest_path_length(G):
        for t, d in dd.items():
            D[s, t] = d
    return D


# ----------------------------------------------------------------------------- float
def mbar_float(H):
    """Return (Mbar, S) with S_{uv} = sum_k |(E_k)_{uv}|."""
    w, V = np.linalg.eigh(H)
    n = len(w)
    cuts = np.where(np.diff(w) > CLTOL)[0] + 1
    bounds = np.concatenate(([0], cuts, [n]))
    M = np.zeros((n, n))
    S = np.zeros((n, n))
    for a, b in zip(bounds[:-1], bounds[1:]):
        if b - a > 1:
            STATS["max_spread"] = max(STATS["max_spread"], float(w[b - 1] - w[a]))
        Vc = V[:, a:b]
        E = Vc @ Vc.T
        M += E * E
        S += np.abs(E)
    if len(cuts):
        STATS["min_gap"] = min(STATS["min_gap"], float(np.min(np.diff(w)[cuts - 1])))
    return M, S, w


def kemeny_float(Aadj):
    d = Aadj.sum(1)
    Dm = 1 / np.sqrt(d)
    N = Aadj * Dm[:, None] * Dm[None, :]
    mu = np.linalg.eigvalsh(N)  # ascending; mu[-1] = 1
    return float(np.sum(1.0 / (1.0 - mu[:-1])))


# ----------------------------------------------------------------------------- exact
def mbar_exact(Hint):
    """Exact Mbar (fmpq_mat) via projection onto the commutant of the integer matrix Hint."""
    n = len(Hint)
    N2 = n * n
    rows = []
    for i in range(n):
        for j in range(n):
            r = [0] * N2
            for k in range(n):
                if Hint[k][j]:
                    r[i * n + k] += Hint[k][j]
                if Hint[i][k]:
                    r[k * n + j] -= Hint[i][k]
            rows.append(r)
    K = fmpz_mat(rows)
    X, d = K.nullspace()
    B = fmpz_mat([[X[r, c] for c in range(d)] for r in range(N2)])
    G = fmpq_mat(B.transpose() * B)
    Bd = fmpq_mat(fmpz_mat([[X[i * n + i, c] for c in range(d)] for i in range(n)]))
    return Bd * G.inv() * Bd.transpose()


def kemeny_exact(Aint):
    n = len(Aint)
    deg = [sum(r) for r in Aint]
    m2 = sum(deg)
    M = []
    for i in range(n):
        row = []
        for j in range(n):
            x = (fmpq(1) if i == j else fmpq(0)) - fmpq(Aint[i][j], deg[i]) + fmpq(deg[j], m2)
            row.append(x)
        M.append(row)
    Z = fmpq_mat(M).inv()
    return sum((Z[i, i] for i in range(n)), fmpq(0)) - 1


def frob_dev_exact(M):
    n = M.nrows()
    s = fmpq(0)
    for i in range(n):
        for j in range(n):
            x = M[i, j] - fmpq(1, n)
            s += x * x
    return s


def sgn(x):
    return int(x > 0) - int(x < 0)


# ----------------------------------------------------------------------------- census
FIELDS = ["g6", "u", "v", "d",
          "PA0", "PA1", "sA", "PL0", "PL1", "sL",
          "retA0", "retA1", "retL0", "retL1",
          "devA0", "devA1", "devL0", "devL1",
          "supA0", "supA1", "supL0", "supL1",
          "dQrel", "sync", "dK", "kem", "exact"]


def run(kind, n, exact_upto, writer):
    t0 = time.time()
    agg = {"n": n, "graphs": 0, "chords": 0,
           "A": {"braess": 0, "tie": 0, "graphs_with": 0},
           "L": {"braess": 0, "tie": 0, "graphs_with": 0},
           "exact_chords": 0, "band_chords": 0}
    for g6, G in gen(kind, n):
        agg["graphs"] += 1
        A0 = nx.to_numpy_array(G, nodelist=range(n))
        L0 = np.diag(A0.sum(1)) - A0
        D = distances(G, n)
        base = {}
        for name, H0 in (("A", A0), ("L", L0)):
            base[name] = mbar_float(H0)
        wl0 = base["L"][2]
        Q0 = wl0[-1] / wl0[1]
        K0 = kemeny_float(A0)
        Aint = A0.astype(int).tolist()
        Lint = L0.astype(int).tolist()
        ex_base = {}
        td = None
        has = {"A": False, "L": False}
        for u in range(n):
            for v in range(u + 1, n):
                if A0[u, v]:
                    continue
                agg["chords"] += 1
                A1 = A0.copy()
                A1[u, v] = A1[v, u] = 1
                L1 = np.diag(A1.sum(1)) - A1
                row = {"g6": g6, "u": u, "v": v, "d": int(D[u, v])}
                res = {}
                for name, H1 in (("A", A1), ("L", L1)):
                    M0, S0, _ = base[name]
                    M1, S1, w1 = mbar_float(H1)
                    res[name] = (M0, M1, w1)
                    row["P%s0" % name] = M0[u, v]
                    row["P%s1" % name] = M1[u, v]
                    row["ret%s0" % name] = M0[u, u] + M0[v, v]
                    row["ret%s1" % name] = M1[u, u] + M1[v, v]
                    row["dev%s0" % name] = float(np.sum((M0 - 1.0 / n) ** 2))
                    row["dev%s1" % name] = float(np.sum((M1 - 1.0 / n) ** 2))
                    row["sup%s0" % name] = S0[u, v]
                    row["sup%s1" % name] = S1[u, v]
                dPA = row["PA1"] - row["PA0"]
                dPL = row["PL1"] - row["PL0"]
                do_exact = n <= exact_upto or abs(dPA) <= BAND or abs(dPL) <= BAND
                if abs(dPA) <= BAND or abs(dPL) <= BAND:
                    agg["band_chords"] += 1
                sA, sL = -sgn(dPA), -sgn(dPL)  # +1 = Braess (decrease)
                if do_exact:
                    agg["exact_chords"] += 1
                    for name, Hint0 in (("A", Aint), ("L", Lint)):
                        if name not in ex_base:
                            ex_base[name] = mbar_exact(Hint0)
                        Hint1 = [r[:] for r in Hint0]
                        if name == "A":
                            Hint1[u][v] = Hint1[v][u] = 1
                        else:
                            Hint1[u][v] = Hint1[v][u] = -1
                            Hint1[u][u] += 1
                            Hint1[v][v] += 1
                        E0, E1 = ex_base[name], mbar_exact(Hint1)
                        s = -sgn(E1[u, v] - E0[u, v])
                        dpf = row["P%s1" % name] - row["P%s0" % name]
                        if abs(dpf) > BAND and s != -sgn(dpf):
                            raise AssertionError("float/exact disagree %s %s %d %d" % (name, g6, u, v))
                        if abs(float(E0[u, v]) - row["P%s0" % name]) > 1e-9:
                            raise AssertionError("float/exact value mismatch")
                        if name == "A":
                            sA = s
                        else:
                            sL = s
                    row["exact"] = 1
                else:
                    row["exact"] = 0
                row["sA"], row["sL"] = sA, sL
                for name, s in (("A", sA), ("L", sL)):
                    if s == 1:
                        agg[name]["braess"] += 1
                        has[name] = True
                    elif s == 0:
                        agg[name]["tie"] += 1
                # classical synchronisation (Laplacian eigenratio)
                wl1 = res["L"][2]
                dQ = wl1[-1] / wl1[1] - Q0
                rel = dQ / Q0
                if abs(rel) <= 1e-6:
                    if td is None:
                        td = cc.TreeData(n, sorted((min(a, b), max(a, b)) for a, b in G.edges()))
                    s, _how = cc.exact_sign(td, u, v)
                    sync = s if s is not None else 99
                else:
                    sync = sgn(rel)
                row["dQrel"], row["sync"] = rel, sync
                # Kemeny
                dK = kemeny_float(A1) - K0
                if abs(dK) <= 1e-9:
                    A1i = A1.astype(int).tolist()
                    kem = sgn(kemeny_exact(A1i) - kemeny_exact(Aint))
                else:
                    kem = sgn(dK)
                row["dK"], row["kem"] = dK, kem
                writer.writerow(row)
        for name in ("A", "L"):
            agg[name]["graphs_with"] += has[name]
    agg["elapsed_s"] = round(time.time() - t0, 1)
    return agg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["trees", "graphs"])
    ap.add_argument("nmin", type=int)
    ap.add_argument("nmax", type=int)
    ap.add_argument("--exact-upto", type=int, default=0)
    args = ap.parse_args()
    os.makedirs(DATA, exist_ok=True)
    sumpath = os.path.join(DATA, "summary_%s%s.json" % (args.kind, os.environ.get("QB_SUFFIX", "")))
    summ = json.load(open(sumpath)) if os.path.exists(sumpath) else {}
    for n in range(args.nmin, args.nmax + 1):
        STATS["min_gap"], STATS["max_spread"] = np.inf, 0.0
        path = os.path.join(DATA, "%s_n%02d%s.csv.gz" % (args.kind, n, os.environ.get("QB_SUFFIX", "")))
        with gzip.open(path, "wt", newline="") as f:
            w = csv.DictWriter(f, fieldnames=FIELDS)
            w.writeheader()
            agg = run(args.kind, n, args.exact_upto, w)
        agg["cluster_min_gap"] = STATS["min_gap"]
        agg["cluster_max_spread"] = STATS["max_spread"]
        agg["exact_upto"] = args.exact_upto
        summ[str(n)] = agg
        json.dump(summ, open(sumpath, "w"), indent=1)
        print(json.dumps(agg), flush=True)


if __name__ == "__main__":
    main()
