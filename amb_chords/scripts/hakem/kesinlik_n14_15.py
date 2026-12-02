#!/usr/bin/env python3
"""Kesinlik denetimi, parcalanabilir surum (ONERI, 2026-12-02); hakem_kesinlik.py'nin n = 14, 15 icin uyarlamasi.
Ozgun betik DEGISMEDI. Ayni uc denetim:
 (a) kesin farkli ozdeger sayisi (flint, deg chi - deg gcd(chi, chi')) = kayan nokta kume sayisi (CLTOL=1e-7), A ve L;
 (b) kiris basina birinci mertebe hata siniri beta(G)+beta(G+e), beta = 4 p(n) eps ||H|| / bosluk, p = n ve p = n^2
     (temkinli); bant disi (|D|>1e-9) olup |D| <= sinir olan kirisler = "sertifikasiz" -> hepsi kesin aritmetikle siniflanir;
 (c) kesin ornekleme: parca basina bant disi en kucuk |D| NSMALL kiris + rastgele NRAND kiris (A ve L ayri);
 (d) EK: tum bant ici (|D|<=1e-9) kirisler kesin aritmetikle siniflanir (kesin D == 0 mi?).
Parcalama: CSV'deki agac (g6) sirasina gore agac indeksi i, i % P == R.  Parca basina bir JSON: <cikti>/kesinlik_nXX_pRofP.json
(once .tmp'ye yazilir, bitince tasinir; var olan parca atlanir).
Kullanim:
  python kesinlik_n14_15.py parca N R P [--veri DIR] [--cikti DIR]
  python kesinlik_n14_15.py kos N P [--isci K] [--veri DIR] [--cikti DIR]     # tum parcalar, K isci surec
  python kesinlik_n14_15.py birlestir N [N ...] [--cikti DIR] [--txt DOSYA]   # parcalari topla, hakem bicimi cikti
Ortam: NSMALL (60), NRAND (40), SEED (20261202)."""
import argparse, csv, gzip, json, os, random, sys, time
from collections import OrderedDict
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, networkx as nx
HERE = os.path.dirname(os.path.abspath(__file__))
for p in (os.environ.get("QB_SRC"), os.path.join(HERE, ".."), os.path.join(HERE, "kaynak")):
    if p and os.path.exists(os.path.join(p, "qbraess.py")):
        sys.path.insert(0, p); break
EPS = float(np.finfo(float).eps); CLTOL = 1e-7; BAND = 1e-9
NSMALL = int(os.environ.get("NSMALL", 60)); NRAND = int(os.environ.get("NRAND", 40)); SEED = int(os.environ.get("SEED", 20261202))
VERI0 = os.path.join(HERE, "..", "..", "data"); CIKTI0 = os.path.join(HERE, "kesinlik_parcalar")

def ndistinct(H):
    from flint import fmpz_mat
    p = fmpz_mat(H).charpoly()
    return p.degree() - p.gcd(p.derivative()).degree()

def float_info(Hs):
    w = np.linalg.eigvalsh(Hs); dif = np.diff(w, axis=-1)
    ncl = 1 + (dif > CLTOL).sum(-1)
    gap = np.where(dif > CLTOL, dif, np.inf).min(-1)
    spread = np.where(dif <= CLTOL, dif, 0).max(-1)
    return ncl, gap, spread, np.abs(w).max(-1)

def exact_delta(H0i, M0, u, v, name, mbar):
    H1 = [r[:] for r in H0i]
    if name == "A":
        H1[u][v] = H1[v][u] = 1
    else:
        H1[u][v] = H1[v][u] = -1; H1[u][u] += 1; H1[v][v] += 1
    d = mbar(H1)[u, v] - M0[u, v]          # kesin rasyonel: Mbar_{G+e}(u,v) - Mbar_G(u,v)
    return -((d > 0) - (d < 0)), d          # isaret: +1 = Braess (P duser), 0 = esit, -1 = artar

KEEP = ("g6", "u", "v", "PA0", "PA1", "sA", "PL0", "PL1", "sL")
def rows_of(veri, n):   # yalniz gerekli sutunlar (bellek)
    return [{k: r[k] for k in KEEP} for r in csv.DictReader(gzip.open(os.path.join(veri, "trees_n%02d.csv.gz" % n), "rt"))]

def parca(n, R, P, veri, cikti):
    OUT = os.path.join(cikti, "kesinlik_n%02d_p%dof%d.json" % (n, R, P))
    if os.path.exists(OUT): return OUT, "atlandi"
    from qbraess import mbar_exact_sym
    t0 = time.time(); os.makedirs(cikti, exist_ok=True)
    byg = OrderedDict()
    for r in rows_of(veri, n): byg.setdefault(r["g6"], []).append(r)
    mine = [(g6, rs) for i, (g6, rs) in enumerate(byg.items()) if i % P == R]
    res = {nm: dict(ntree=0, nchord=0, cl_mismatch=0, min_gap=float("inf"), max_spread=0.0, max_beta_n=0.0,
                    out=[], band=[]) for nm in "AL"}
    for g6, rs in mine:
        G = nx.from_graph6_bytes(g6.encode())
        A0 = nx.to_numpy_array(G, nodelist=range(n)); L0 = np.diag(A0.sum(1)) - A0
        us = np.array([int(r["u"]) for r in rs]); vs = np.array([int(r["v"]) for r in rs]); m = len(rs); k = np.arange(m)
        A1 = np.repeat(A0[None], m, 0); A1[k, us, vs] = A1[k, vs, us] = 1
        L1 = np.repeat(L0[None], m, 0); L1[k, us, vs] = L1[k, vs, us] = -1; L1[k, us, us] += 1; L1[k, vs, vs] += 1
        for nm, H0, H1 in (("A", A0, A1), ("L", L0, L1)):
            R_ = res[nm]; R_["ntree"] += 1; R_["nchord"] += m
            c0, g0, s0, nr0 = float_info(H0[None]); c1, g1, s1, nr1 = float_info(H1)
            H0i = H0.astype(int).tolist()
            if ndistinct(H0i) != c0[0]: R_["cl_mismatch"] += 1
            H1i = H1.astype(int)
            for j in range(m):
                if ndistinct(H1i[j].tolist()) != c1[j]: R_["cl_mismatch"] += 1
            R_["min_gap"] = min(R_["min_gap"], float(g0.min()), float(g1.min()))
            R_["max_spread"] = max(R_["max_spread"], float(s0.max()), float(s1.max()))
            for j, r in enumerate(rs):
                dl = float(r["P%s1" % nm]) - float(r["P%s0" % nm])
                b_n = 4 * n * EPS * (nr0[0] / g0[0] + nr1[j] / g1[j])
                R_["max_beta_n"] = max(R_["max_beta_n"], float(b_n))
                rec = (abs(dl), dl, g6, int(r["u"]), int(r["v"]), int(r["s" + nm]), float(b_n))
                (R_["out"] if abs(dl) > BAND else R_["band"]).append(rec)
    rng = random.Random(SEED * 1000003 + n * 1009 + R)
    cache = {}
    def ex(nm, g6, u, v):
        key = (nm, g6)
        if key not in cache:
            cache.clear()
            G = nx.from_graph6_bytes(g6.encode()); A0 = nx.to_numpy_array(G, nodelist=range(n))
            H0 = A0 if nm == "A" else np.diag(A0.sum(1)) - A0
            H0i = H0.astype(int).tolist(); cache[key] = (H0i, mbar_exact_sym(H0i))
        H0i, M0 = cache[key]
        return exact_delta(H0i, M0, u, v, nm, mbar_exact_sym)
    summary = {}
    for nm in "AL":
        R_ = res[nm]; out = sorted(R_["out"], key=lambda t: t[0])
        unc_n = [t for t in out if t[0] <= t[6]]            # |D| <= beta(G)+beta(G+e), p = n
        unc_n2 = [t for t in out if t[0] <= n * t[6]]       # p = n^2
        small = out[:NSMALL]; rest = out[NSMALL:]
        rnd = rng.sample(rest, min(NRAND, len(rest)))
        chk = {}
        for grp, lst in (("kucuk", small), ("rastgele", rnd), ("sertifikasiz", unc_n2)):
            for t in lst: chk.setdefault((t[2], t[3], t[4]), (t, set()))[1].add(grp)
        bad = []; ngrp = {"kucuk": 0, "rastgele": 0, "sertifikasiz": 0}; badgrp = dict(ngrp); changed = []
        for (g6, u, v), (t, grps) in sorted(chk.items(), key=lambda kv: kv[0][0]):
            sx, d = ex(nm, g6, u, v)
            for gq in grps: ngrp[gq] += 1
            ok = (sx == t[5]) and abs(float(d) - t[1]) <= 1e-9
            if not ok:
                for gq in grps: badgrp[gq] += 1
                bad.append(dict(g6=g6, u=u, v=v, tablo_isaret=t[5], kesin_isaret=sx, dl=t[1], kesin_dl=float(d)))
        bandx = dict(n=len(R_["band"]), kesin_sifir=0, kesin_sifir_degil=[], tablo_isaret_sifir_degil=0)
        for t in R_["band"]:
            if t[5] != 0: bandx["tablo_isaret_sifir_degil"] += 1
            sx, d = ex(nm, t[2], t[3], t[4])
            if d == 0: bandx["kesin_sifir"] += 1
            else: bandx["kesin_sifir_degil"].append(dict(g6=t[2], u=t[3], v=t[4], tablo_isaret=t[5], kesin_isaret=sx, kesin_dl=float(d), dl=t[1]))
        summary[nm] = dict(ntree=R_["ntree"], nchord=R_["nchord"], cl_mismatch=R_["cl_mismatch"], min_gap=R_["min_gap"],
                           max_spread=R_["max_spread"], max_beta_n=R_["max_beta_n"], n_out=len(out),
                           min_out=out[0][0] if out else None, unc_n=len(unc_n), unc_n2=len(unc_n2),
                           unc_n2_list=[dict(g6=t[2], u=t[3], v=t[4], dl=t[1]) for t in unc_n2[:200]],
                           kontrol=ngrp, uyumsuz=badgrp, uyumsuz_list=bad, bant=bandx)
    summary["_meta"] = dict(n=n, R=R, P=P, ntree=len(mine), sure_s=round(time.time() - t0, 1), nsmall=NSMALL, nrand=NRAND, seed=SEED)
    tmp = OUT + ".tmp"
    with open(tmp, "w") as f: json.dump(summary, f)
    os.replace(tmp, OUT)
    return OUT, "tamam %.0fs" % (time.time() - t0)

def kos(n, P, isci, veri, cikti):
    import concurrent.futures as cf, subprocess
    def one(R):
        t0 = time.time()
        pr = subprocess.run([sys.executable, os.path.abspath(__file__), "parca", str(n), str(R), str(P), "--veri", veri, "--cikti", cikti],
                            capture_output=True, text=True)
        return R, (pr.stdout.strip() or pr.stderr[-300:]), time.time() - t0
    done = 0
    with cf.ThreadPoolExecutor(max_workers=isci) as ex_:
        for R, msg, dt in ex_.map(one, range(P)):
            done += 1; print(time.strftime("%H:%M:%S"), "PARCA n=%d %d/%d %s [%d/%d]" % (n, R, P, msg, done, P), flush=True)

def birlestir(ns, cikti, txt):
    lines = []
    for n in ns:
        fs = sorted(f for f in os.listdir(cikti) if f.startswith("kesinlik_n%02d_p" % n) and f.endswith(".json"))
        if not fs: continue
        Ps = {int(f.split("of")[1].split(".")[0]) for f in fs}
        assert len(Ps) == 1, Ps
        P = Ps.pop(); eksik = P - len(fs)
        S = [json.load(open(os.path.join(cikti, f))) for f in fs]
        lines.append("n=%d: parca %d/%d%s, agac=%d" % (n, len(fs), P, " (EKSIK %d)" % eksik if eksik else "", sum(s["A"]["ntree"] for s in S)))
        for nm in "AL":
            Z = [s[nm] for s in S]
            tot = lambda key: sum(z[key] for z in Z)
            mn = [z["min_out"] for z in Z if z["min_out"] is not None]
            lines.append(f"n={n} H={nm}: kume_sayisi_uyumsuzlugu={tot('cl_mismatch')} min_bosluk={min(z['min_gap'] for z in Z):.3e} "
                         f"maks_yayilma={max(z['max_spread'] for z in Z):.1e} maks_sinir(p=n)={max(z['max_beta_n'] for z in Z):.2e} "
                         f"kiris={tot('nchord')} bant_disi={tot('n_out')} en_kucuk_bant_disi|D|={min(mn):.3e} "
                         f"sertifikasiz(p=n)={tot('unc_n')} sertifikasiz(p=n^2)={tot('unc_n2')}")
            kc = {g: sum(z["kontrol"][g] for z in Z) for g in ("kucuk", "rastgele", "sertifikasiz")}
            ub = {g: sum(z["uyumsuz"][g] for z in Z) for g in ("kucuk", "rastgele", "sertifikasiz")}
            lines.append(f"   kesin sinanan bant disi kiris: en_kucuk(parca basina {S[0]['_meta']['nsmall']})={kc['kucuk']} uyumsuz={ub['kucuk']}; "
                         f"rastgele={kc['rastgele']} uyumsuz={ub['rastgele']}; sertifikasiz(p=n^2)={kc['sertifikasiz']} uyumsuz={ub['sertifikasiz']}")
            bn = tot_b = sum(z["bant"]["n"] for z in Z); bz = sum(z["bant"]["kesin_sifir"] for z in Z)
            bt = sum(z["bant"]["tablo_isaret_sifir_degil"] for z in Z)
            lines.append(f"   bant ici (|D|<=1e-9) kiris={bn}: kesin D == 0 olan={bz}, kesin D != 0 olan={bn - bz}, tabloda isareti 0 olmayan={bt}")
            for z in Z:
                for b in z["bant"]["kesin_sifir_degil"][:5]: lines.append("   BANT_ICI_SIFIR_DEGIL " + json.dumps(b))
                for b in z["uyumsuz_list"][:5]: lines.append("   UYUMSUZ " + json.dumps(b))
    s = "\n".join(lines); print(s)
    if txt: open(txt, "w").write(s + "\n")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); sp = ap.add_subparsers(dest="cmd", required=True)
    a = sp.add_parser("parca"); a.add_argument("n", type=int); a.add_argument("R", type=int); a.add_argument("P", type=int)
    b = sp.add_parser("kos"); b.add_argument("n", type=int); b.add_argument("P", type=int); b.add_argument("--isci", type=int, default=os.cpu_count() or 2)
    c = sp.add_parser("birlestir"); c.add_argument("n", type=int, nargs="+"); c.add_argument("--txt")
    for x in (a, b, c):
        x.add_argument("--veri", default=VERI0); x.add_argument("--cikti", default=CIKTI0)
    g = ap.parse_args()
    if g.cmd == "parca":
        o, msg = parca(g.n, g.R, g.P, g.veri, g.cikti); print(os.path.basename(o), msg)
    elif g.cmd == "kos": kos(g.n, g.P, g.isci, g.veri, g.cikti)
    else: birlestir(g.n, g.cikti, g.txt)
