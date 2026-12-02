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
PART = os.environ.get("QB_PART", "")  # e.g. "0/3": nauty res/mod split, for runs < 15 min


def gen(kind, n):
    if kind == "trees":
        cmd = ["nauty-gentreeg", "-q", str(n)]
    else:
        cmd = ["nauty-geng", "-cq", str(n)]
    if PART:
        cmd.append(PART)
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


def batch_quant(Hs, us, vs, full_M=False):
    """Batched float quantities for matrices Hs (m,n,n) and pairs (us[j], vs[j]).

    Returns P = Mbar_{uv}, ret = Mbar_uu + Mbar_vv, dev = ||Mbar - J/n||_F^2,
    sup = sum over eigenspaces |(E)_{uv}|, Mbar (if full_M) and eigenvalues w.
    Degenerate eigenvalues: C_jk = 1 iff |w_j - w_k| < CLTOL, Mbar = sum_jk C_jk W_j o W_k
    with W_j = v_j v_j^T (equivalent to summing Schur squares of the eigenprojections).
    """
    m, n, _ = Hs.shape
    w, V = np.linalg.eigh(Hs)
    C = (np.abs(w[:, :, None] - w[:, None, :]) < CLTOL).astype(float)
    dif = np.diff(w, axis=1)
    big = dif[dif > CLTOL]
    small = dif[dif <= CLTOL]
    if big.size:
        STATS["min_gap"] = min(STATS["min_gap"], float(big.min()))
    if small.size:
        STATS["max_spread"] = max(STATS["max_spread"], float(small.max()))
    W = V[:, :, None, :] * V[:, None, :, :]          # (m, x, y, j)
    T = W @ C[:, None, :, :]                          # (m, x, y, k)
    M = np.sum(T * W, axis=-1)                        # (m, x, y)
    k = np.arange(m)
    P = M[k, us, vs]
    ret = M[k, us, us] + M[k, vs, vs]
    dev = np.sum((M - 1.0 / n) ** 2, axis=(1, 2))
    a = V[k, us, :] * V[k, vs, :]                     # (m, n)
    Ca = np.einsum("mjk,mk->mj", C, a)
    sup = np.sum(np.abs(Ca) / C.sum(-1), axis=-1)
    return P, ret, dev, sup, (M if full_M else None), w


def kemeny_batch(As):
    d = As.sum(-1)
    Dm = 1 / np.sqrt(d)
    N = As * Dm[:, :, None] * Dm[:, None, :]
    mu = np.linalg.eigvalsh(N)
    return np.sum(1.0 / (1.0 - mu[:, :-1]), axis=-1)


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
    # columns d.. of X are zero (flint convention); checked on the Gram matrix below
    XtX = X.transpose() * X
    G = fmpq_mat(fmpz_mat([[XtX[r, c] for c in range(d)] for r in range(d)]))
    if d < N2 and XtX[d, d] != 0:
        raise ArithmeticError("unexpected nullspace layout")
    Bd = fmpq_mat(fmpz_mat([[X[i * n + i, c] for c in range(d)] for i in range(n)]))
    return Bd * G.inv() * Bd.transpose()


def mbar_exact_sym(Hint):
    """Same as mbar_exact, on the symmetric part of the commutant (H symmetric).

    P(X) = sum_k E_k X E_k maps symmetric X to symmetric matrices, so the projection of
    e_v e_v^T onto the commutant is its projection onto the symmetric commutant
    {X = X^T : XH = HX}.  For symmetric X, XH - HX is antisymmetric, so only the
    equations i < j are needed.  Inner product: <X,Y> = sum_i x_ii y_ii + 2 sum_{i<j} x_ij y_ij.
    """
    n = len(Hint)
    idx = {}
    for i in range(n):
        for j in range(i, n):
            idx[(i, j)] = len(idx)
    N = len(idx)

    def var(a, b):
        return idx[(a, b)] if a <= b else idx[(b, a)]
    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            r = [0] * N
            for k in range(n):
                if Hint[k][j]:
                    r[var(i, k)] += Hint[k][j]
                if Hint[i][k]:
                    r[var(k, j)] -= Hint[i][k]
            rows.append(r)
    if not rows:
        rows = [[0] * N]
    X, d = fmpz_mat(rows).nullspace()
    wts = [0] * N
    for (a, b), t in idx.items():
        wts[t] = 1 if a == b else 2
    Xr = [[int(X[r, c]) for c in range(d)] for r in range(N)]
    WX = fmpz_mat([[wts[r] * Xr[r][c] for c in range(d)] for r in range(N)])
    B = fmpz_mat(Xr)
    G = fmpq_mat(B.transpose() * WX)
    Bd = fmpq_mat(fmpz_mat([Xr[idx[(i, i)]] for i in range(n)]))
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
        iu, iv = np.triu_indices(n, 1)
        mask = A0[iu, iv] == 0
        us, vs = iu[mask], iv[mask]
        m = len(us)
        k = np.arange(m)
        A1s = np.repeat(A0[None], m, axis=0)
        A1s[k, us, vs] = 1
        A1s[k, vs, us] = 1
        L1s = np.repeat(L0[None], m, axis=0)
        L1s[k, us, vs] = -1
        L1s[k, vs, us] = -1
        L1s[k, us, us] += 1
        L1s[k, vs, vs] += 1
        bq = {}
        for name, H0, H1s in (("A", A0, A1s), ("L", L0, L1s)):
            bq[name] = (batch_quant(H0[None], np.array([0]), np.array([1]), full_M=True),
                        batch_quant(H1s, us, vs))
        dev0 = {name: float(np.sum((bq[name][0][4][0] - 1.0 / n) ** 2)) for name in bq}
        Kall = kemeny_batch(A1s)
        for j in range(m):
            u, v = int(us[j]), int(vs[j])
            if True:
                agg["chords"] += 1
                A1 = A1s[j]
                row = {"g6": g6, "u": u, "v": v, "d": int(D[u, v])}
                res = {}
                for name in ("A", "L"):
                    M0 = bq[name][0][4][0]
                    S0 = base[name][1]
                    P1, ret1, dev1, sup1, _M, w1 = bq[name][1]
                    res[name] = (None, None, w1[j])
                    row["P%s0" % name] = M0[u, v]
                    row["P%s1" % name] = P1[j]
                    row["ret%s0" % name] = M0[u, u] + M0[v, v]
                    row["ret%s1" % name] = ret1[j]
                    row["dev%s0" % name] = dev0[name]
                    row["dev%s1" % name] = dev1[j]
                    row["sup%s0" % name] = S0[u, v]
                    row["sup%s1" % name] = sup1[j]
                dPA = row["PA1"] - row["PA0"]
                dPL = row["PL1"] - row["PL0"]
                if abs(dPA) <= BAND or abs(dPL) <= BAND:
                    agg["band_chords"] += 1
                sA, sL = -sgn(dPA), -sgn(dPL)  # +1 = Braess (decrease)
                row["exact"] = 0  # bitmask: 1 = A decided exactly, 2 = L decided exactly
                for bit, name, Hint0, dpf in ((1, "A", Aint, dPA), (2, "L", Lint, dPL)):
                    if not (n <= exact_upto or abs(dpf) <= BAND):
                        continue
                    if name not in ex_base:
                        ex_base[name] = mbar_exact_sym(Hint0)
                    Hint1 = [r[:] for r in Hint0]
                    if name == "A":
                        Hint1[u][v] = Hint1[v][u] = 1
                    else:
                        Hint1[u][v] = Hint1[v][u] = -1
                        Hint1[u][u] += 1
                        Hint1[v][v] += 1
                    E0, E1 = ex_base[name], mbar_exact_sym(Hint1)
                    s = -sgn(E1[u, v] - E0[u, v])
                    if abs(dpf) > BAND and s != -sgn(dpf):
                        raise AssertionError("float/exact disagree %s %s %d %d" % (name, g6, u, v))
                    if abs(float(E0[u, v]) - row["P%s0" % name]) > 1e-9 or \
                            abs(float(E1[u, v]) - row["P%s1" % name]) > 1e-9:
                        raise AssertionError("float/exact value mismatch")
                    if name == "A":
                        sA = s
                    else:
                        sL = s
                    row["exact"] |= bit
                if row["exact"]:
                    agg["exact_chords"] += 1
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
                dK = float(Kall[j]) - K0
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
    sumpath = os.path.join(DATA, "summary_%s%s.json" % (args.kind, os.environ.get("QB_SUFFIX", "") + (("_p" + PART.replace("/", "of")) if PART else "")))
    summ = json.load(open(sumpath)) if os.path.exists(sumpath) else {}
    for n in range(args.nmin, args.nmax + 1):
        STATS["min_gap"], STATS["max_spread"] = np.inf, 0.0
        path = os.path.join(DATA, "%s_n%02d%s.csv.gz" % (args.kind, n, os.environ.get("QB_SUFFIX", "") + (("_p" + PART.replace("/", "of")) if PART else "")))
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
