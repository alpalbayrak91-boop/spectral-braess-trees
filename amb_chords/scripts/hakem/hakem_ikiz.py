#!/usr/bin/env python3
"""HAKEM (2026-12-02): ikiz kollar teoremi, Onerme 3 ve Grone-Merris-Sunder denetimi.

(1) GMS: n <= NMAX butun agaclarda, 1'den buyuk her tam sayi L-ozdegeri lambda icin
    lambda | n, katlilik 1, ozvektorde sifir koordinat yok (kesin, flint).
(2) Ikiz yapraklar (m = 1), agac CSV'leri n <= NMAX: kesin Delta = (E_1(a,a) - 1/2) - E_3(a,a)
    hesaplanir; CSV'deki isaret (sL) ve kayan nokta Delta ile karsilastirilir.
(3) Ikiz kollar (m >= 1): w'ye asili esit uzunlukta iki sarkik yol, uclari u, v. Ongorulen
    Delta = sum_{k tek} s(l_k) (4/N) cos^2(k pi/2N) - sum_{k cift} s(l_k) (4/N) sin^2(k pi/2N),
    N = 2m+1, l_k = 2 - 2cos(k pi/N), s(l) = (E_l(u,u) + E_l(u,v))/2 (T'de). CSV ile karsilastirilir.
    Kesin "carpisma yok" kosulu: gcd(chi_sym, p_tek * p_cift) = 1 ise Delta = 0 olmali.
(4) Agaclardaki butun L-esitlikleri (sL = 0) siniflanir: ikiz kol mu, degil mi.
(5) Genel ikizler (N(a) = N(b), derece d), bagli cizge CSV'leri n <= GMAX:
    kesin Delta = (E_d(a,a) - 1/2) - E_{d+2}(a,a), CSV isaretiyle karsilastirilir.
"""
import csv, gzip, math, os, subprocess, sys
from collections import Counter, defaultdict
import numpy as np
import networkx as nx
from flint import fmpz_mat, fmpq_mat, fmpq, fmpz_poly

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "data")
NMAX = int(os.environ.get("NMAX", 13))
GMAX = int(os.environ.get("GMAX", 8))
NMIN = int(os.environ.get("NMIN", 3))
SKIP = os.environ.get("SKIP", "")  # ornek: "gms,graphs"

def lap_int(G, n):
    L = [[0]*n for _ in range(n)]
    for a, b in G.edges():
        L[a][b] = L[b][a] = -1; L[a][a] += 1; L[b][b] += 1
    return L

def proj_diag_exact(L, lam, a):
    """E_lam(a,a) ve satir a (kesin); lam tam sayi."""
    n = len(L)
    Mx = fmpz_mat([[L[i][j] - (lam if i == j else 0) for j in range(n)] for i in range(n)])
    X, d = Mx.nullspace()
    if d == 0:
        return fmpq(0), None
    N = fmpq_mat(fmpz_mat([[X[i, c] for c in range(d)] for i in range(n)]))
    E = N * (N.transpose() * N).inv() * N.transpose()
    return E[a, a], E

def charpoly(L):
    return fmpz_mat(L).charpoly()

# ---------------------------------------------------------------- (1) GMS
def gms_check():
    bad = 0; seen = Counter()
    for n in range(3, NMAX+1):
        out = subprocess.run(["nauty-gentreeg", "-q", str(n)], capture_output=True, check=True).stdout
        for line in out.split():
            G = nx.from_sparse6_bytes(line) if line.startswith(b":") else nx.from_graph6_bytes(line); L = lap_int(G, n)
            cp = charpoly(L)
            c, facs = cp.factor()
            for f, e in facs:
                if f.degree() == 1 and f[1] in (1, -1):
                    lam = int(-f[0] * f[1])
                    if lam <= 1:
                        continue
                    seen[(n, lam)] += 1
                    _, E = proj_diag_exact(L, lam, 0)
                    Mx = fmpz_mat([[L[i][j] - (lam if i == j else 0) for j in range(n)] for i in range(n)])
                    X, d = Mx.nullspace()
                    zeros = any(X[i, 0] == 0 for i in range(n))
                    if n % lam != 0 or e != 1 or d != 1 or zeros:
                        bad += 1; print("GMS IHLALI", n, line, lam, e, d, zeros)
    print("(1) GMS: tam sayi ozdeger>1 (n,lambda)->agac sayisi:", dict(sorted(seen.items())))
    print("(1) GMS ihlal sayisi:", bad)

# ---------------------------------------------------------------- yardimcilar
def eig_clusters(Lf):
    w, V = np.linalg.eigh(Lf)
    cuts = np.where(np.diff(w) > 1e-7)[0] + 1
    b = np.concatenate(([0], cuts, [len(w)]))
    return [(w[x:y].mean(), V[:, x:y] @ V[:, x:y].T) for x, y in zip(b[:-1], b[1:])]

def twin_arm(G, u, v):
    """u, v ikiz kol uclariysa m dondur, degilse 0."""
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

def arm_polys(m):
    B = [[0]*m for _ in range(m)]
    for i in range(m):
        B[i][i] = 2
        if i + 1 < m:
            B[i][i+1] = B[i+1][i] = -1
    B[0][0] = 1
    B4 = [[(4 if i == j else 0) - B[i][j] for j in range(m)] for i in range(m)]
    return fmpz_mat(B).charpoly(), fmpz_mat(B4).charpoly()

def predicted_delta(cl, u, v, m):
    N = 2*m + 1; tot = 0.0
    for k in range(1, 2*m+1):
        lam = 2 - 2*math.cos(k*math.pi/N)
        s = 0.0
        for th, E in cl:
            if abs(th - lam) < 1e-7:
                s = (E[u, u] + E[u, v]) / 2
        wgt = (4/N) * (math.cos(k*math.pi/(2*N))**2 if k % 2 else -math.sin(k*math.pi/(2*N))**2)
        tot += s * wgt
    return tot

# ---------------------------------------------------------------- (2)(3)(4) agaclar
def trees_check():
    for n in range(NMIN, NMAX+1):
        path = os.path.join(DATA, "trees_n%02d.csv.gz" % n)
        stats = Counter(); maxerr = 0.0; ties_other = []
        cache = {}
        for r in csv.DictReader(gzip.open(path, "rt")):
            g6, u, v = r["g6"], int(r["u"]), int(r["v"]); sL = int(r["sL"])
            if g6 not in cache:
                G = nx.from_graph6_bytes(g6.encode()); L = lap_int(G, n)
                cache.clear(); cache[g6] = (G, L, None, charpoly(L))
            G, L, cl, cp = cache[g6]
            m = twin_arm(G, u, v)
            if sL == 0:
                stats["esit_toplam"] += 1
            if m == 0:
                if sL == 0:
                    stats["esit_ikizkol_degil"] += 1; ties_other.append((g6, u, v, r["d"]))
                continue
            if cl is None:
                cl = eig_clusters(np.array(L, dtype=float)); cache[g6] = (G, L, cl, cp)
            dcsv = float(r["PL1"]) - float(r["PL0"])
            dp = predicted_delta(cl, u, v, m)
            maxerr = max(maxerr, abs(dp - dcsv))
            podd, peven = arm_polys(m)
            q, rem = divmod(cp, podd)
            assert rem == 0
            nocoll = q.gcd(podd * peven).degree() == 0
            stats["ikizkol_m%d" % m] += 1
            stats["ikizkol_m%d_s%+d" % (m, sL)] += 1
            if nocoll:
                stats["ikizkol_m%d_carpismasiz" % m] += 1
                if sL != 0:
                    stats["IHLAL_carpismasiz_ama_esit_degil"] += 1
            if sL == 0:
                stats["esit_ikizkol"] += 1
                if not nocoll:
                    stats["esit_ikizkol_carpismali"] += 1
            if m == 1:  # Onerme 3: kesin
                e1, _ = proj_diag_exact(L, 1, u); e3, _ = proj_diag_exact(L, 3, u)
                dex = (e1 - fmpq(1, 2)) - e3
                sx = -((dex > 0) - (dex < 0))
                if sx != sL:
                    stats["IHLAL_m1_kesin_isaret"] += 1
                if abs(float(dex) - dcsv) > 1e-9:
                    stats["IHLAL_m1_kesin_deger"] += 1
                if n % 3 and sx == 1:
                    stats["IHLAL_3_bolmuyor_ama_Braess"] += 1
                stats["m1_kesin_%s" % {1: "Braess", 0: "esit", -1: "artar"}[sx]] += 1
                if n % 3 == 0:
                    has3 = e3 > 0
                    stats["m1_3|n_E3_var" if has3 else "m1_3|n_E3_yok"] += 1
        print(f"(2-4) n={n}: maks|ongoru-CSV|={maxerr:.2e} ", dict(sorted(stats.items())))
        if ties_other:
            print("   ikiz kol olmayan esitlikler (ilk 10):", ties_other[:10])

# ---------------------------------------------------------------- (5) genel ikizler
def graphs_check():
    for n in range(3, GMAX+1):
        path = os.path.join(DATA, "graphs_n%02d.csv.gz" % n)
        if not os.path.exists(path):
            continue
        st = Counter(); cache = {}
        for r in csv.DictReader(gzip.open(path, "rt")):
            g6, u, v = r["g6"], int(r["u"]), int(r["v"])
            if g6 not in cache:
                cache.clear(); G = nx.from_graph6_bytes(g6.encode())
                cache[g6] = (G, lap_int(G, n), set(int(round(x)) for x in np.linalg.eigvalsh(np.array(lap_int(G, n), float)) if abs(x - round(x)) < 1e-9))
            G, L, intev = cache[g6]
            if set(G[u]) != set(G[v]):
                continue
            d = G.degree(u); sL = int(r["sL"])
            ed, _ = proj_diag_exact(L, d, u); ed2, _ = proj_diag_exact(L, d+2, u)
            dex = (ed - fmpq(1, 2)) - ed2
            sx = -((dex > 0) - (dex < 0))
            st["ikiz"] += 1
            st["kesin_%s" % {1: "Braess", 0: "esit", -1: "artar"}[sx]] += 1
            if sx != sL: st["IHLAL_isaret"] += 1
            if abs(float(dex) - (float(r["PL1"]) - float(r["PL0"]))) > 1e-9: st["IHLAL_deger"] += 1
            if ed2 == 0 and sx == 1: st["IHLAL_d+2_yok_ama_Braess"] += 1
            st["d+2_ozdeger" if ed2 > 0 else "d+2_ozdeger_degil(ya da a'da gorunmez)"] += 1
        print(f"(5) cizge n={n}:", dict(sorted(st.items())))

if __name__ == "__main__":
    if "gms" not in SKIP: gms_check()
    trees_check()
    if "graphs" not in SKIP: graphs_check()
