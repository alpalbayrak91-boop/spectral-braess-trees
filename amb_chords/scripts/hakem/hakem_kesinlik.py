#!/usr/bin/env python3
"""HAKEM (2026-12-02): bant disi kayan nokta isaretlerinin denetimi (agaclar).

(a) Kumeleme sertifikasi: her G ve G+e icin (A ve L) kesin farkli ozdeger sayisi
    = deg chi - deg gcd(chi, chi') ; kayan nokta kume sayisiyla (CLTOL = 1e-7) karsilastirilir.
(b) Birinci mertebe hata siniri: |dMbar_uv| <= 4 ||dH|| / gap,  ||dH|| <= p(n) eps ||H||_2,
    p(n) = n ve p(n) = n^2 (temkinli). Bant disi (|Delta| > 1e-9) olup |Delta| <= beta(G) + beta(G+e)
    olan kirisler sayilir.
(c) Kesin ornekleme: (i) her n icin bant disi en kucuk |Delta| 60 kiris (A ve L ayri),
    (ii) n = SAMPLE_N icin rastgele 200 bant disi kiris; kesin Mbar ile isaret karsilastirilir.
Kullanim: nice -n 19 python hakem_kesinlik.py 10 13
"""
import csv, gzip, os, random, sys
from collections import defaultdict
import numpy as np, networkx as nx
from flint import fmpz_mat
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from qbraess import mbar_exact_sym

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data")
EPS = np.finfo(float).eps; CLTOL = 1e-7; BAND = 1e-9
SAMPLE_N = int(os.environ.get("SAMPLE_N", 11)); NSMALL = int(os.environ.get("NSMALL", 60))
random.seed(20261202)

def ndistinct(H):
    p = fmpz_mat(H).charpoly()
    return p.degree() - p.gcd(p.derivative()).degree()

def float_info(Hs):
    w = np.linalg.eigvalsh(Hs)
    dif = np.diff(w, axis=-1)
    ncl = 1 + (dif > CLTOL).sum(-1)
    gap = np.where(dif > CLTOL, dif, np.inf).min(-1)
    spread = np.where(dif <= CLTOL, dif, 0).max(-1)
    norm = np.abs(w).max(-1)
    return ncl, gap, spread, norm

def exact_sign(Hint0, u, v, name):
    H1 = [r[:] for r in Hint0]
    if name == "A":
        H1[u][v] = H1[v][u] = 1
    else:
        H1[u][v] = H1[v][u] = -1; H1[u][u] += 1; H1[v][v] += 1
    d = mbar_exact_sym(H1)[u, v] - mbar_exact_sym(Hint0)[u, v]
    return -((d > 0) - (d < 0)), d

def main(n0, n1):
    for n in range(n0, n1 + 1):
        rows = list(csv.DictReader(gzip.open(os.path.join(DATA, "trees_n%02d.csv.gz" % n), "rt")))
        byg = defaultdict(list)
        for r in rows: byg[r["g6"]].append(r)
        res = {nm: {"cl_mismatch": 0, "min_gap": np.inf, "max_spread": 0.0, "unc_n": 0, "unc_n2": 0,
                    "out": [], "max_beta_n": 0.0} for nm in "AL"}
        for g6, rs in byg.items():
            G = nx.from_graph6_bytes(g6.encode())
            A0 = nx.to_numpy_array(G, nodelist=range(n)); L0 = np.diag(A0.sum(1)) - A0
            us = np.array([int(r["u"]) for r in rs]); vs = np.array([int(r["v"]) for r in rs]); m = len(rs); k = np.arange(m)
            A1 = np.repeat(A0[None], m, 0); A1[k, us, vs] = A1[k, vs, us] = 1
            L1 = np.repeat(L0[None], m, 0); L1[k, us, vs] = L1[k, vs, us] = -1; L1[k, us, us] += 1; L1[k, vs, vs] += 1
            for nm, H0, H1 in (("A", A0, A1), ("L", L0, L1)):
                R = res[nm]
                c0, g0, s0, nr0 = float_info(H0[None]); c1, g1, s1, nr1 = float_info(H1)
                H0i = H0.astype(int).tolist()
                if ndistinct(H0i) != c0[0]: R["cl_mismatch"] += 1
                for j in range(m):
                    if ndistinct(H1[j].astype(int).tolist()) != c1[j]: R["cl_mismatch"] += 1
                R["min_gap"] = min(R["min_gap"], g0.min(), g1.min()); R["max_spread"] = max(R["max_spread"], s0.max(), s1.max())
                for j, r in enumerate(rs):
                    dl = float(r["P%s1" % nm]) - float(r["P%s0" % nm])
                    b_n = 4 * n * EPS * (nr0[0] / g0[0] + nr1[j] / g1[j])
                    R["max_beta_n"] = max(R["max_beta_n"], b_n)
                    if abs(dl) > BAND:
                        if abs(dl) <= b_n: R["unc_n"] += 1
                        if abs(dl) <= n * b_n: R["unc_n2"] += 1
                        R["out"].append((abs(dl), dl, g6, int(r["u"]), int(r["v"]), int(r["s" + nm]), H0i))
        for nm in "AL":
            R = res[nm]; out = sorted(R["out"], key=lambda t: t[0])
            print(f"n={n} H={nm}: kume_sayisi_uyumsuzlugu={R['cl_mismatch']} min_bosluk={R['min_gap']:.3e} "
                  f"maks_yayilma={R['max_spread']:.1e} maks_sinir(p=n)={R['max_beta_n']:.2e} "
                  f"bant_disi={len(out)} en_kucuk_bant_disi|D|={out[0][0]:.3e} "
                  f"sertifikasiz(p=n)={R['unc_n']} sertifikasiz(p=n^2)={R['unc_n2']}", flush=True)
            chk = out[:NSMALL]
            if n == SAMPLE_N:
                chk = chk + random.sample(out, 200)
            bad = 0
            for _, dl, g6, u, v, s, H0i in chk:
                Hi = H0i
                sx, dex = exact_sign(Hi, u, v, nm)
                if sx != s or abs(float(dex) - dl) > 1e-9: bad += 1; print("  UYUMSUZ", nm, g6, u, v, s, sx, dl, float(dex))
            print(f"   kesin sinanan {len(chk)} bant disi kiris (en kucuk {min(NSMALL, len(out))}"
                  f"{' + rastgele 200' if n == SAMPLE_N else ''}): uyumsuz={bad}", flush=True)

if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))
