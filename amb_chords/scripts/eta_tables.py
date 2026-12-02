"""Markdown summary of data/eta_counts.json (third revision: ordered pairs pooled, either/both; ties = no drop).
Per-n rows; phi = ties counted as no drop, phi* = pairs/chords whose label depends on a tie left out."""
import json, math, os
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
d = json.load(open(os.path.join(D, "eta_counts.json")))
N = range(3, 11)


def phi(a, b, c, e):
    den = math.sqrt((a + b) * (c + e) * (a + c) * (b + e)); return (a * e - b * c) / den if den else float("nan")


def ph(x):  # stored [drop&QB, drop&notQB, nodrop&QB, nodrop&notQB]
    return phi(x[0], x[2], x[1], x[3])


out = [f"Kurallar: {d['rules']}", f"İki yöntem en büyük farkı (bütün n): {d['maxdiff_krylov_vs_idempotent']:.2e}"]
for hn in "LA":
    for dr, desc in (("ord", "sıralı çiftler (havuz)"), ("either", "en az bir yönde düşer"), ("both", "iki yönde de düşer")):
        out += [f"\n**eta, H0 = {hn}, {desc}**\n",
                "| n | toplam | düşer | düşmez | (eşitlik) | phi(A) | phi(L) | phi*(A) | phi*(L) |",
                "|---|---|---|---|---|---|---|---|---|"]
        tot = {k: [0] * 4 for k in ("QBA", "QBL", "QBA_notie", "QBL_notie")}; s = [0, 0, 0]
        for n in N:
            c = d[str(n)]["cnt"]; b = c.get(f"{hn}|{dr}", {})
            xs = {k: c.get(f"{hn}|{dr}|{k}", [0] * 4) for k in tot}
            for k in tot: tot[k] = [p + q for p, q in zip(tot[k], xs[k])]
            s = [s[0] + b.get("drop", 0), s[1] + b.get("nodrop", 0), s[2] + b.get("tie", 0)]
            out.append(f"| {n} | {b.get('drop',0)+b.get('nodrop',0)} | {b.get('drop',0)} | {b.get('nodrop',0)} | {b.get('tie',0)} | "
                       + " | ".join(f"{ph(xs[k]):.3f}" for k in ("QBA", "QBL", "QBA_notie", "QBL_notie")) + " |")
        out.append(f"| **3-10** | {s[0]+s[1]} | {s[0]} | {s[1]} | {s[2]} | "
                   + " | ".join(f"**{ph(tot[k]):.3f}**" for k in ("QBA", "QBL", "QBA_notie", "QBL_notie")) + " |")
open(os.path.join(D, "eta_tables.md"), "w").write("\n".join(out) + "\n")
print("\n".join(out))
