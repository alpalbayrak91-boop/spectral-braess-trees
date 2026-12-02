"""Indirilen parcalari birlestirip trees_nXX.csv.gz yazar. Kullanim: python merge_parts.py <cikti_dizini> <hedef_data_dizini> n..."""
import glob, gzip, re, sys, os
src, dst = sys.argv[1], sys.argv[2]
for n in map(int, sys.argv[3:]):
    fs = sorted(glob.glob(f"{src}/trees_n{n:02d}_p*of*.csv.gz"), key=lambda f: int(re.search(r"_p(\d+)of", f).group(1)))
    P = {int(re.search(r"of(\d+)", f).group(1)) for f in fs}
    assert len(P) == 1 and len(fs) == P.pop(), ("eksik parca", n, len(fs))
    with gzip.open(f"{dst}/trees_n{n:02d}.csv.gz", "wt") as o:
        for i, f in enumerate(fs):
            L = gzip.open(f, "rt").read().splitlines()
            o.write("\n".join(L if i == 0 else L[1:]) + "\n")
    print(n, "birlestirildi", len(fs), "parca")
