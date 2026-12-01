# OEIS Yeni Dizi Hazir Gonderim Paketi (2026-11-29)

- **Durum:** Dogrudan `https://oeis.org/submit.html` formuna kopyala-yapistir hazir (`chr(36) = 0`, KURAL-3 uyumlu).
- **On-Kontrol Kaniti:**
  1. Yerel OEIS arsivi (`OEIS 2026-01`, `392,167` dizi): `B(n)` (`2,8,27,69,180,453,1143,2876,7227`), `B_edges(n)` (`10,33,107,354,1022,2947,8741,25314`) ve alkan `b_chem_edges(n)` (`3,7,6,30,78,200,580,1489,3994,10909`) icin **0 eslesme**.
  2. Canli web aramasi (`site:oeis.org`, 29 Kasim 2026): **0 eslesme**.
  3. Uc bagimsiz hesaplama motoru (saf Python Householder-QL, NumPy LAPACK `eigvalsh` ve C++17 OpenMP sekuler + 80-bit `long double` QL) + Lean 4.36.0 (`0 sorry`) ile dogrulanmistir.
- **OEIS Editor Kurali Notu:** `LINKS (%H)` satirlari Sean A. Irvine'in onceki taslak (`A400041`/`A400042`) uyarisi uyarinca **yazar soyadina gore kesin alfabetik** (`Barahona` -> `Coletta` -> `Pecora` -> `Witthaut`) siralanmistir; arXiv on-baskisi yayinlandiginda `Alp Albayrak` satiri en uste eklenecektir.

## Dizi 1 (Ana Aday #1): `B(n)` — Spektral Eszamanlanabilirlik Braess Paradoksu Gosteren Etiketsiz Agac Sayisi (`n = 1..18`)

### Tek-Blok OEIS Formati (`%I, %S, %N, %C, %H, %e, %o, %Y, %K, %O, %A`)

```text
%I A000000
%S A000000 0,0,0,0,0,0,2,8,27,69,180,453,1143,2876,7227,18320,46709,120029
%N A000000 Number of unlabeled trees on n vertices admitting at least one chord addition that strictly increases the Laplacian eigenratio lambda_n(L) / lambda_2(L).
%C A000000 For a connected graph G on n >= 2 vertices with combinatorial Laplacian L = D - A and eigenvalues 0 = lambda_1 < lambda_2 <= ... <= lambda_n, the eigenratio Q(G) = lambda_n / lambda_2 governs linear synchronizability of diffusively coupled oscillators in the Pecora-Carroll master stability framework (smaller Q(G) implies wider synchronizability).
%C A000000 Adding a non-edge e to a tree T monotonically increases both lambda_2 and lambda_n, yet a(n) counts the isomorphism classes of n-vertex trees T for which at least one chord e satisfies Q(T + e) > Q(T) (a synchronizability Braess paradox).
%C A000000 No tree on n <= 6 vertices exhibits the paradox: a(1) = ... = a(6) = 0.
%C A000000 At n = 7, out of A000055(7) = 11 unlabeled trees, exactly a(7) = 2 trees exhibit the paradox: the symmetric spider S(2,2,2) (where lambda_2 = (3 - sqrt(5))/2 has multiplicity 2 and remains pinned while lambda_7 = 3 + sqrt(2) strictly increases under 9 chords) and the asymmetric spider S(3,2,1) (where a simple Fiedler eigenvalue is outpaced by lambda_7 under 1 hub-to-leaf chord).
%C A000000 Although a(n) = 0 for n <= 6, the fraction a(n)/A000055(n) exceeds 1/2 at n = 9 (27/47) and reaches 46709/48629 (approx. 96.05%) at n = 17 and 120029/123867 (approx. 96.90%) at n = 18.
%H A000000 Mauricio Barahona and Louis M. Pecora, <a href="https://doi.org/10.1103/PhysRevLett.89.054101">Synchronization in Small-World Systems</a>, Phys. Rev. Lett. 89 (2002), 054101.
%H A000000 Tommaso Coletta and Philippe Jacquod, <a href="https://doi.org/10.1103/PhysRevE.93.032222">Linear stability and the Braess paradox in coupled-oscillator networks and electric power grids</a>, Phys. Rev. E 93 (2016), 032222.
%H A000000 Louis M. Pecora and Thomas L. Carroll, <a href="https://doi.org/10.1103/PhysRevLett.80.2109">Master Stability Functions for Synchronized Coupled Systems</a>, Phys. Rev. Lett. 80 (1998), 2109-2112.
%H A000000 Dirk Witthaut and Marc Timme, <a href="https://doi.org/10.1088/1367-2630/14/8/083036">Braess's paradox in oscillator networks, desynchronization and power outage</a>, New J. Phys. 14 (2012), 083036.
%e A000000 For n = 7, the two trees counted by a(7) = 2 are:
%e A000000 (1) Spider S(2,2,2) with edges {{0,1},{0,2},{0,3},{1,4},{2,5},{3,6}}: Q(T) = (3 + sqrt(2))/((3 - sqrt(5))/2) = 11.556561..., whereas adding {0,4} keeps lambda_2 = (3 - sqrt(5))/2 and raises lambda_7 to the largest root 5.164247... of x^4 - 11*x^3 + 40*x^2 - 55*x + 21 = 0, giving Q(T + {0,4}) = 13.520176... > Q(T).
%e A000000 (2) Spider S(3,2,1) with edges {{0,1},{0,2},{0,3},{1,4},{4,6},{2,5}}: adding {0,5} raises Q from 16.649338... to 17.245184... .
%o A000000 (Python)
%o A000000 import networkx as nx, numpy as np
%o A000000 def a(n):
%o A000000     if n < 3: return 0
%o A000000     cnt = 0
%o A000000     for T in nx.nonisomorphic_trees(n):
%o A000000         L0 = nx.laplacian_matrix(T).toarray().astype(float)
%o A000000         ev0 = np.linalg.eigvalsh(L0)
%o A000000         q0 = ev0[-1] / ev0[1]
%o A000000         found = False
%o A000000         for u in range(n):
%o A000000             for v in range(u + 1, n):
%o A000000                 if T.has_edge(u, v): continue
%o A000000                 L1 = L0.copy()
%o A000000                 L1[u, u] += 1; L1[v, v] += 1; L1[u, v] -= 1; L1[v, u] -= 1
%o A000000                 ev1 = np.linalg.eigvalsh(L1)
%o A000000                 if ev1[-1] / ev1[1] - q0 > 1e-9:
%o A000000                     found = True; break
%o A000000             if found: break
%o A000000         if found: cnt += 1
%o A000000     return cnt
%o A000000 print([a(n) for n in range(1, 12)])
%Y A000000 Cf. A000055 (total unlabeled trees), A000272, A000602.
%K A000000 nonn,more,hard
%O A000000 1,7
%A A000000 Alp Albayrak, Nov 29 2026
```

## Dizi 2 (Ana Aday #2): `B_edges(n)` — Etiketsiz `n`-Koseli Agaclarda Toplam Spektral Braess Kiris Sayisi (`n = 1..18`)

### Tek-Blok OEIS Formati (`%I, %S, %N, %C, %H, %e, %o, %Y, %K, %O, %A`)

```text
%I A000001
%S A000001 0,0,0,0,0,0,10,33,107,354,1022,2947,8741,25314,73230,212467,613563,1773496
%N A000001 Total number of chord additions across one representative of each isomorphism class of n-vertex unlabeled trees that strictly increase the Laplacian eigenratio lambda_n(L) / lambda_2(L).
%C A000001 Across all A000055(n) isomorphism classes of unlabeled trees T on n vertices, there are A000055(n) * binomial(n-1, 2) ways to add a single non-tree edge e = {u,v} (counted with multiplicity over labeled vertex pairs of one representative tree per isomorphism class).
%C A000001 a(n) counts how many such pairs (T, e) satisfy Q(T + e) > Q(T), where Q(G) = lambda_n(L(G)) / lambda_2(L(G)) is the combinatorial Laplacian eigenratio measuring linear synchronizability degradation (Braess paradox in coupled oscillator networks).
%C A000001 Note that pairs (T, e) are counted over labeled non-edges of each unlabeled tree representative (not up to graph automorphism of T + e); thus at n = 7, S(2,2,2) contributes 3 hub-to-leaf chords of distance 2 and 6 arm-to-leaf chords of distance 3, while S(3,2,1) contributes 1 chord, giving a(7) = 3 + 6 + 1 = 10 out of 11 * 15 = 165 candidate chords.
%C A000001 For n = 16 and n = 17, all near-tie chords were verified in 80-bit extended precision with a clean separation between exact symmetry ties (|Q(T+e) - Q(T)| < 5*10^(-15)) and the minimum positive Braess shift (> 3.5*10^(-7)).
%H A000001 Mauricio Barahona and Louis M. Pecora, <a href="https://doi.org/10.1103/PhysRevLett.89.054101">Synchronization in Small-World Systems</a>, Phys. Rev. Lett. 89 (2002), 054101.
%H A000001 Tommaso Coletta and Philippe Jacquod, <a href="https://doi.org/10.1103/PhysRevE.93.032222">Linear stability and the Braess paradox in coupled-oscillator networks and electric power grids</a>, Phys. Rev. E 93 (2016), 032222.
%H A000001 Dirk Witthaut and Marc Timme, <a href="https://doi.org/10.1088/1367-2630/14/8/083036">Braess's paradox in oscillator networks, desynchronization and power outage</a>, New J. Phys. 14 (2012), 083036.
%e A000001 a(n) = 0 for 1 <= n <= 6 because none of the 0 + 0 + 1 + 6 + 18 + 60 = 85 chords on trees of order <= 6 increases lambda_n / lambda_2.
%e A000001 a(7) = 10: 9 chords on the symmetric spider S(2,2,2) plus 1 chord on S(3,2,1).
%e A000001 a(8) = 33 out of 23 * 21 = 483 total chords across the 23 unlabeled trees on 8 vertices.
%o A000001 (Python)
%o A000001 import networkx as nx, numpy as np
%o A000001 def a(n):
%o A000001     if n < 3: return 0
%o A000001     tot = 0
%o A000001     for T in nx.nonisomorphic_trees(n):
%o A000001         L0 = nx.laplacian_matrix(T).toarray().astype(float)
%o A000001         ev0 = np.linalg.eigvalsh(L0)
%o A000001         q0 = ev0[-1] / ev0[1]
%o A000001         for u in range(n):
%o A000001             for v in range(u + 1, n):
%o A000001                 if T.has_edge(u, v): continue
%o A000001                 L1 = L0.copy()
%o A000001                 L1[u, u] += 1; L1[v, v] += 1; L1[u, v] -= 1; L1[v, u] -= 1
%o A000001                 ev1 = np.linalg.eigvalsh(L1)
%o A000001                 if ev1[-1] / ev1[1] - q0 > 1e-9:
%o A000001                     tot += 1
%o A000001     return tot
%o A000001 print([a(n) for n in range(1, 12)])
%Y A000001 Cf. A000055, A000602.
%K A000001 nonn,more,hard
%O A000001 1,7
%A A000001 Alp Albayrak, Nov 29 2026
```

## Yedek / 2. Dalga Adayi (Ilk 2 Taslak Onaylandiktan Sonra): Alkan Karbon Iskeletlerinde (`A000602`) Sikloalkan Braess Halka Kapanislari (`n = 1..18`)

```text
%I A000002
%S A000002 0,0,0,3,7,6,30,78,200,580,1489,3994,10909,29539,79821,217857,592375,1617111
%N A000002 Total number of tetravalent-preserving chord additions (max degree <= 4) across one representative of each n-carbon alkane skeleton (A000602) that strictly decrease the normalized Laplacian spectral gap lambda_2(I - D^(-1/2)*A*D^(-1/2)).
%C A000002 Every alkane isomer on n >= 8 carbons admits at least one such Braess ring closure; unconstrained vs chemically valid chord counts first diverge at n = 9 (205 vs 200) due to quaternary carbons.
%H A000002 Fan R. K. Chung, <a href="https://doi.org/10.1090/cbms/092">Spectral Graph Theory</a>, CBMS Regional Conference Series in Mathematics, Vol. 92, Amer. Math. Soc., 1997.
%Y A000002 Cf. A000602, A000055.
%K A000002 nonn,more
%O A000002 1,4
%A A000002 Alp Albayrak, Nov 29 2026
```

## Dizi 3 (Tamamlayici Aday #3): `I(n)` — Spektral BraessBagisik (Immune) Etiketsiz Agac Sayisi (`n = 1..18`)

```text
%I A000003
%S A000003 1,1,1,2,3,6,9,15,20,37,55,98,158,283,514,1000,1920,3838
%N A000003 Number of unlabeled trees on n vertices for which no single chord addition strictly increases the Laplacian eigenratio lambda_n(L) / lambda_2(L).
%C A000003 Equals A000055(n) - B(n); agrees with A000055(n) for 1 <= n <= 6 and satisfies a(n)/A000055(n) = 3838/123867 (approx. 3.10%) at n = 18.
%Y A000003 Cf. A000055.
%K A000003 nonn,more,hard
%O A000003 1,4
%A A000003 Alp Albayrak, Dec 01 2026
```
