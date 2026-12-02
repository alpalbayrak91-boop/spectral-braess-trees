#!/usr/bin/env python3
"""Generate the LaTeX table fragments of the preprint from the census data files.

Reads  ../data/tables_trees.json, ../data/tables_graphs.json, ../data/eta_counts.json
Writes ../makale/tab_trees.tex, tab_graphs.tex, tab_distance.tex, tab_assoc.tex,
       tab_eta.tex, and ../makale/sayilar.tex (macros for numbers quoted in the text).
No numbers are typed by hand; rerun after any change of the data.
"""
import json
import math
from fractions import Fraction
import os

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "..", "data")
O = os.path.join(HERE, "..", "paper")

T = json.load(open(os.path.join(D, "tables_trees.json")))
G = json.load(open(os.path.join(D, "tables_graphs.json")))
E = json.load(open(os.path.join(D, "eta_counts.json")))


def fmt(x):
    return f"{x:,}".replace(",", "{,}")


def fr(a, b):
    return f"{a / b:.4f}"


def phi(a, b, c, d):
    den = math.sqrt((a + b) * (c + d) * (a + c) * (b + d))
    return (a * d - b * c) / den if den else float("nan")


def oddsr(a, b, c, d):
    return (a * d) / (b * c) if b * c else float("inf")


def write(name, s):
    open(os.path.join(O, name), "w").write(s)


# ---------------------------------------------------------------- Table: trees
def census_rows(tab, ns, with_sync):
    rows = []
    for n in ns:
        r = tab["per_n"][str(n)]
        cells = [str(n), fmt(r["graphs"]), fmt(r["chords"]),
                 fmt(r["QB_A"]), fr(r["QB_A"], r["chords"]), fr(r["graphs_with_A"], r["graphs"]),
                 fmt(r["QB_L"]), fr(r["QB_L"], r["chords"]), fr(r["graphs_with_L"], r["graphs"]),
                 fmt(r["QB_AL"]), fmt(r["tie_A"]), fmt(r["tie_L"])]
        if with_sync:
            cells.append(fmt(r["sync_braess"]))
        rows.append(" & ".join(cells) + r" \\")
    return rows


hdr_t = (r"$n$ & trees & chords & $b_A$ & $b_A/c$ & $t_A$ & $b_L$ & $b_L/c$ & $t_L$ & "
         r"$b_{A\wedge L}$ & ties$_A$ & ties$_L$ & sync \\")
write("tab_trees.tex", "\n".join([r"\begin{tabular}{@{}rrrrrrrrrrrrr@{}}", r"\toprule", hdr_t,
                                  r"\midrule"] + census_rows(T, range(3, 16), True)
                                 + [r"\bottomrule", r"\end{tabular}", ""]))
hdr_g = (r"$n$ & graphs & chords & $b_A$ & $b_A/c$ & $g_A$ & $b_L$ & $b_L/c$ & $g_L$ & "
         r"$b_{A\wedge L}$ & ties$_A$ & ties$_L$ \\")
write("tab_graphs.tex", "\n".join([r"\begin{tabular}{@{}rrrrrrrrrrrr@{}}", r"\toprule", hdr_g,
                                   r"\midrule"] + census_rows(G, range(3, 9), False)
                                  + [r"\bottomrule", r"\end{tabular}", ""]))

# ---------------------------------------------------------------- Table: distance
NS = (13, 15)
bd = {n: T["by_distance"][str(n)] for n in NS}
dmax = max(int(k) for k in bd[15])
rows = []
for d in range(2, dmax + 1):
    cells = [str(d)]
    for n in NS:
        v = bd[n].get(str(d))
        if v is None:
            cells += ["", "", ""]
        else:
            cells += [fmt(v[0]), f"{v[1] / v[0]:.3f}", f"{v[2] / v[0]:.3f}"]
    rows.append(" & ".join(cells) + r" \\")
write("tab_distance.tex", "\n".join(
    [r"\begin{tabular}{@{}r rrr rrr@{}}", r"\toprule",
     r" & \multicolumn{3}{c}{$n = 13$} & \multicolumn{3}{c}{$n = 15$} \\",
     r"\cmidrule(lr){2-4}\cmidrule(lr){5-7}",
     r"$d_T(u,v)$ & chords & $b_A/c$ & $b_L/c$ & chords & $b_A/c$ & $b_L/c$ \\", r"\midrule"]
    + rows + [r"\bottomrule", r"\end{tabular}", ""]))

# ---------------------------------------------------------------- Table: associations
# cross keys: bits (QB_A, QB_L, sync, kem); ties count as "not AMB"
PAIRS = [("A", "L", 0, 1), ("A", "sync", 0, 2), ("L", "sync", 1, 2), ("A", "Kem", 0, 3),
         ("L", "Kem", 1, 3), ("sync", "Kem", 2, 3)]


def tab2(cross, i, j):
    a = b = c = d = 0
    for k, v in cross.items():
        x, y = k[i] == "1", k[j] == "1"
        if x and y:
            a += v
        elif x:
            b += v
        elif y:
            c += v
        else:
            d += v
    return a, b, c, d


rows = []
pooled = {p: [0, 0, 0, 0] for p in PAIRS}
for n in range(3, 16):
    cr = T["per_n"][str(n)]["cross"]
    cells = [str(n)]
    for p in PAIRS:
        t = tab2(cr, p[2], p[3])
        pooled[p] = [x + y for x, y in zip(pooled[p], t)]
        if n >= 10:
            cells.append(f"{phi(*t):.3f}")
    if n >= 10:
        rows.append(" & ".join(cells) + r" \\")
rows.append(r"\midrule")
rows.append(" & ".join([r"3--15 ($\varphi$)"] + [f"{phi(*pooled[p]):.3f}" for p in PAIRS]) + r" \\")
rows.append(" & ".join([r"3--15 (OR)"] + [f"{oddsr(*pooled[p]):.2f}" for p in PAIRS]) + r" \\")
gcr = {}
for n in range(3, 9):
    for k, v in G["per_n"][str(n)]["cross"].items():
        gcr[k] = gcr.get(k, 0) + v
rows.append(" & ".join([r"graphs $\le 8$ ($\varphi$)"] + [f"{phi(*tab2(gcr, p[2], p[3])):.3f}" for p in PAIRS]) + r" \\")
hdr = " & ".join([r"$n$"] + [f"{p[0]}--{p[1]}" for p in PAIRS]) + r" \\"
write("tab_assoc.tex", "\n".join([r"\begin{tabular}{@{}lrrrrrr@{}}", r"\toprule", hdr, r"\midrule"]
                                 + rows + [r"\bottomrule", r"\end{tabular}", ""]))

# ---------------------------------------------------------------- Table: eta
# Third revision: no u->v / v->u split (it depended on the gentreeg numbering); ordered pairs pooled, and the two
# symmetric combinations.  Ties (|d eta| <= 1e-9) count as "no drop"; phi* leaves out pairs/chords whose label
# depends on a tie (sensitivity).  Stored order: [drop&QB, drop&notQB, nodrop&QB, nodrop&notQB].
rows = []
ETA = {}
DIRS = [("ord", "ordered pairs"), ("either", "$\\ge 1$ direction"), ("both", "both directions")]
for hn, hl in (("L", r"$L - i\kappa\lvert w\rangle\langle w\rvert$"),
               ("A", r"$A - i\kappa\lvert w\rangle\langle w\rvert$")):
    for dr, dl in DIRS:
        drop = tie = nod = 0
        acc = {k: [0] * 4 for k in ("QBA", "QBL", "QBA_notie", "QBL_notie")}
        for n in range(3, 11):
            c = E[str(n)]["cnt"]
            b = c.get(f"{hn}|{dr}", {})
            drop += b.get("drop", 0)
            tie += b.get("tie", 0)
            nod += b.get("nodrop", 0)
            for key in acc:
                x = c.get(f"{hn}|{dr}|{key}", [0] * 4)
                for i, v in enumerate((x[0], x[2], x[1], x[3])):   # QB&drop, QB&nodrop, notQB&drop, notQB&nodrop
                    acc[key][i] += v
        tot = drop + nod
        ph = {k: phi(*v) for k, v in acc.items()}
        ETA[(hn, dr)] = {"drop": drop, "nodrop": nod, "tie": tie, "tot": tot, **ph}
        rows.append(" & ".join([hl if dr == "ord" else "", dl, fmt(tot), fmt(drop), fmt(nod), fmt(tie),
                                f"{ph['QBA']:.3f}", f"{ph['QBL']:.3f}",
                                f"{ph['QBA_notie']:.3f}", f"{ph['QBL_notie']:.3f}"]) + r" \\")
    if hn == "L":
        rows.append(r"\midrule")
write("tab_eta.tex", "\n".join(
    [r"\begin{tabular}{@{}llrrrrrrrr@{}}", r"\toprule",
     r"model & counted over & total & $\eta$ drops & no drop & (ties) & $\varphi(\eta, b_A)$ & $\varphi(\eta, b_L)$"
     r" & $\varphi^*(\eta, b_A)$ & $\varphi^*(\eta, b_L)$ \\",
     r"\midrule"] + rows + [r"\bottomrule", r"\end{tabular}", ""]))
phis = [v[k] for v in ETA.values() for k in ("QBA", "QBL")]
phis_nt = [v[k] for v in ETA.values() for k in ("QBA_notie", "QBL_notie")]
c10 = E["10"]["cnt"]
EM = {"EtaChords": fmt(sum(E[str(n)]["chords"] for n in range(3, 11))),
      "EtaPairs": fmt(2 * sum(E[str(n)]["chords"] for n in range(3, 11))),
      "EtaPhiMin": f"{min(phis):.2f}", "EtaPhiMax": f"{max(phis):.2f}",
      "EtaPhiMinNT": f"{min(phis_nt):.2f}", "EtaPhiMaxNT": f"{max(phis_nt):.2f}",
      "EtaTiesOrdL": fmt(ETA[("L", "ord")]["tie"]), "EtaTiesOrdA": fmt(ETA[("A", "ord")]["tie"]),
      "EtaTenEither": fmt(c10["L|either"]["drop"]),
      "EtaTenEitherA": fmt(c10["L|either|QBA"][0]), "EtaTenEitherL": fmt(c10["L|either|QBL"][0]),
      "EtaMaxDiff": "$%s \\times 10^{%d}$" % tuple((lambda s: (s.split("e")[0], int(s.split("e")[1])))(
          f"{E['maxdiff_krylov_vs_idempotent']:.1e}"))}
print("eta", EM)

# ---------------------------------------------------------------- macros for the text
r13, r14, r15 = (T["per_n"][str(n)] for n in (13, 14, 15))
tot_tree_chords = sum(T["per_n"][str(n)]["chords"] for n in range(3, 16))
tot_trees = sum(T["per_n"][str(n)]["graphs"] for n in range(3, 16))
tot_graph_chords = sum(G["per_n"][str(n)]["chords"] for n in range(3, 9))
tot_graphs = sum(G["per_n"][str(n)]["graphs"] for n in range(3, 9))
m = {
    "TotTrees": fmt(tot_trees), "TotTreeChords": fmt(tot_tree_chords),
    "TotGraphs": fmt(tot_graphs), "TotGraphChords": fmt(tot_graph_chords),
    "FracAfifteen": fr(r15["QB_A"], r15["chords"]), "FracLfifteen": fr(r15["QB_L"], r15["chords"]),
    "TreeFracAfifteen": fr(r15["graphs_with_A"], r15["graphs"]),
    "TreeFracLfifteen": fr(r15["graphs_with_L"], r15["graphs"]),
    "FracAthirteen": fr(r13["QB_A"], r13["chords"]), "FracLthirteen": fr(r13["QB_L"], r13["chords"]),
    "PhiALpooled": f"{phi(*pooled[PAIRS[0]]):.3f}", "PhiAsyncpooled": f"{phi(*pooled[PAIRS[1]]):.3f}",
    "PhiLsyncpooled": f"{phi(*pooled[PAIRS[2]]):.3f}",
    "PhiAKempooled": f"{phi(*pooled[PAIRS[3]]):.3f}", "PhiLKempooled": f"{phi(*pooled[PAIRS[4]]):.3f}",
    "ChordsFifteen": fmt(r15["chords"]), "TreesFifteen": fmt(r15["graphs"]),
    "TiesLfourteen": fmt(r14["tie_L"]), "TiesLfifteen": fmt(r15["tie_L"]),
}
m.update(EM)
gA = sum(G["per_n"][str(n)]["QB_A"] for n in range(3, 9)); gL = sum(G["per_n"][str(n)]["QB_L"] for n in range(3, 9))
g78 = sum(G["per_n"][str(n)]["chords"] for n in (7, 8))
gfr = [G["per_n"][str(n)][k] / G["per_n"][str(n)]["chords"] for n in (7, 8) for k in ("QB_A", "QB_L")]
m.update({"GraphFracA": f"{gA / tot_graph_chords:.3f}", "GraphFracL": f"{gL / tot_graph_chords:.3f}",
          "GraphShareSevenEight": f"{100 * g78 / tot_graph_chords:.1f}",
          "GraphFracSevenEightMin": f"{min(gfr):.2f}", "GraphFracSevenEightMax": f"{max(gfr):.2f}"})
write("sayilar.tex", "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in m.items()))
print("ok", m)

# ---------------------------------------------------------------- Table: small exact examples (H = L)
X = json.load(open(os.path.join(O, "ornekler.json")))
F = json.load(open(os.path.join(D, "families_exact.json")))
PICK = [  # (description, g6, u, v)
    (r"$K_{1,3} = S(1,1,1)$", "Cs", 1, 2),
    (r"$S(1,1,2)$", "Di_", 2, 3),
    (r"$S(1,1,3)$", "Ei_G", 2, 3),
    (r"$S(2,2,1)$", "EkE?", 2, 4),
    (r"$S(2,2,2)$", "FkE?G", 2, 4),
    (r"$S(3,3,1)$", "Gh_GK?", 3, 6),
]


def q(s):
    a, _, b = s.partition("/")
    return int(a) if not b else (int(a), int(b))


def tex(s):
    a, _, b = s.partition("/")
    if not b:
        return f"${a}$"
    neg = a.startswith("-")
    return f"${'-' if neg else ''}{a.lstrip('-')}/{b}$"


rows = []
PICK.insert(0, (r"$P_3 = S(1,1)$", "Bo", 1, 2))
for desc, g6, u, v in PICK:
    r = next(r for r in X["records"] if r["g6"] == g6 and {r["u"], r["v"]} == {u, v})
    rows.append(" & ".join([desc, str(r["n"]), str(r["m"]), tex(r["before"]), tex(r["after"]),
                            tex(r["delta"]), tex(r.get("E1uu", "")) if "E1uu" in r else "",
                            tex(r.get("E3uu", "")) if "E3uu" in r else ""]) + r" \\")
p5 = F["path_end_end"]["5"]["L"]
rows.append(" & ".join([r"$P_5 = S(2,2)$", "5", "2", tex(p5[0]), tex(p5[1]), tex(str(Fraction(p5[1]) - Fraction(p5[0]))), "", ""]) + r" \\")
write("tab_examples.tex", "\n".join(
    [r"\begin{tabular}{@{}lrrcccccc@{}}" .replace("cccccc", "ccccc"), r"\toprule",
     r"tree & $n$ & $m$ & $\widehat M_T(u,v)$ & $\widehat M_{T+uv}(u,v)$ & $\Delta_L$ & $E_1(u,u)$ & $E_3(u,u)$ \\",
     r"\midrule"] + rows + [r"\bottomrule", r"\end{tabular}", ""]))
print("examples ok; identity violations:", X["identity_violations_m1"])

# ---------------------------------------------------------------- Table: precision certificate (trees n = 10..15)
import re
CERT = {}
for fn in ("hakem/cikti_kesinlik.txt", "hakem/cikti_kesinlik_n14_15.txt"):
    cur = None
    for line in open(os.path.join(HERE, fn)):
        mm = re.match(r"n=(\d+) H=([AL]): (.*)", line)
        if mm:
            cur = (int(mm.group(1)), mm.group(2))
            body = mm.group(3)
            kv = {k: re.search(re.escape(k) + r"=(\S+)", body).group(1) for k in
                  ("kume_sayisi_uyumsuzlugu", "min_bosluk", "maks_sinir(p=n)", "bant_disi",
                   "en_kucuk_bant_disi|D|", "sertifikasiz(p=n)", "sertifikasiz(p=n^2)")}
            CERT[cur] = {"mis": int(kv["kume_sayisi_uyumsuzlugu"]), "gap": float(kv["min_bosluk"]),
                         "bound": float(kv["maks_sinir(p=n)"]), "off": int(kv["bant_disi"]),
                         "mind": float(kv["en_kucuk_bant_disi|D|"]),
                         "unc": int(kv["sertifikasiz(p=n)"]) + int(kv["sertifikasiz(p=n^2)"]),
                         "ex": 0, "exbad": 0}
        elif cur and "kesin sinanan" in line:
            nums = [int(x) for x in re.findall(r"=(\d+)", line)]
            # n<=13 format: '... (en kucuk 60 + rastgele 200): uyumsuz=0' ; n>=14 format: pairs
            if "parca basina" in line:
                CERT[cur]["ex"] = nums[0] + nums[2]
                CERT[cur]["exbad"] = nums[1] + nums[3] + nums[5]
            else:
                mm2 = re.search(r"kesin sinanan (\d+)", line)
                CERT[cur]["ex"] = int(mm2.group(1))
                CERT[cur]["exbad"] = nums[-1]


def sci(x):
    m_, e_ = f"{x:.1e}".split("e")
    return f"${m_} \\times 10^{{{int(e_)}}}$"


rows = []
for (n, h) in sorted(CERT):
    c = CERT[(n, h)]
    rows.append(" & ".join([str(n), h, str(c["mis"]), sci(c["gap"]), sci(c["bound"]), fmt(c["off"]),
                            sci(c["mind"]), str(c["unc"]), fmt(c["ex"]), str(c["exbad"])]) + r" \\")
write("tab_cert.tex", "\n".join(
    [r"\begin{tabular}{@{}rlrcccrcrrr@{}}".replace("rrr@", "rr@"), r"\toprule",
     r"$n$ & $H$ & (a) & min.\ gap & max.\ bound & outside band & min.\ $\lvert\Delta\rvert$ outside & uncert. & (c) exact & mism. \\",
     r"\midrule"] + rows + [r"\bottomrule", r"\end{tabular}", ""]))
c15 = CERT[(15, "L")]
BOUND15L = f"{c15['bound']:.2e}"
cm = {"CertGapFifteenL": sci(c15["gap"]), "CertBoundFifteenL": sci(c15["bound"]),
      "CertMinDFifteenL": sci(c15["mind"]),
      "CertExactTotal": fmt(sum(c["ex"] for c in CERT.values())),
      "CertMaxBoundAll": sci(max(c["bound"] for c in CERT.values())),
      # the first-order bound is linear in p(n): with p(n) = n^2 it is n times the p(n) = n value
      "CertBoundFifteenLsq": sci(15 * c15["bound"]),
      "CertBoundFifteenLtwo": "$%s \\times 10^{%d}$" % (BOUND15L.split("e")[0], int(BOUND15L.split("e")[1]))}
open(os.path.join(O, "sayilar.tex"), "a").write("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in cm.items()))
print("cert ok", cm, sum(c["mis"] + c["unc"] + c["exbad"] for c in CERT.values()))

# total Laplacian ties in trees (all n) -- all are twin-arm chords (hakem/cikti_ikiz*.txt, data/esitlik_ikizkol_n15.txt)
tl = sum(T["per_n"][str(n)]["tie_L"] for n in range(3, 16))
open(os.path.join(O, "sayilar.tex"), "a").write("\\newcommand{\\TiesLtotal}{%s}\n" % fmt(tl))
print("TiesLtotal", tl)
