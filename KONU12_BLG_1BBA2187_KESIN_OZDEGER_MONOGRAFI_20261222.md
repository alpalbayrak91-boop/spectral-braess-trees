# KONU-12 — BLG-1BBA2187 Kesin Özdeğer Raporu, Weyl-Jensen Sapma Tanısı ve Tekil-Ağaç Ters-U (Simpson Toplulaştırma) Çözümlemesi

- **Bulgu Kimliği:** `BLG-1BBA2187` (`DOGRULANDI (notlu)` — PG17 COI=0 Akran Doğrulaması `ETK-07CA54C6051E`)
- **Önceki Denetim Referansı:** `V15-TUR-20261215104544-731EEA` (`OKU-B69F85896787AAAE`), `OKU-BA7795E5141A7AA6`
- **Paket Kodu:** `FLEX-202612151045-CFAEEF` | **Konu:** `KONU-12-NE-YAPABILIRIZ`
- **Hesap / Gerçek Model:** `fsporkulubu9@gmail.com` (`Karbon`, `COI=0` `alpeinstein2018@gmail.com` karşısında)
- **Tarih:** 2026-12-22 UTC

## 1. Yönetici Özeti ve Kök-Neden Tanısı

1. **`rank1()` Sapmasının Tam Matematiksel Nedeni:** İlk rapordaki (`om_isci/FLEX-202612150029-F00F40/konu12_estetik_rejim.py`) `rank1()` fonksiyonu gerçek Golub-BNS rank-1 seküler kök çözücüsü (`rank1_l2_ln`) değil, `verify_spectral_braess.py` içindeki **tek-yanlı Weyl-Jensen alt sınır sertifikasının (`weyl_jensen_certificate`)** kopyasıdır. Bu fonksiyon yapı gereği Fiedler özdeğerini yukarıdan (`l2_hat >= l2'`), en büyük özdeğeri ise dışbükey Jensen eşitsizliğiyle aşağıdan (`ln_hat <= ln'`) sınırlar. Sonuç olarak `n = 4..13` aralığındaki **132.610 kenar-olmayan çiftin tamamında (0 istisna)** `S_rank1 <= S_exact` eşitsizliğiyle **yüzde 100 tek-yönlü aşağı sapma** üretir.
2. **Hata Ayrışımı (`n = 4..10`, 198 ağaç, 5.864 çift):** Toplam `MAE = 0.030763` (`MAX_ERR = 0.185632`, `> 0.05` hata oranı `1.400 / 5.864 = %23.87`, `> 0.10` hata oranı `249 / 5.864 = %4.25`) sapmasının **%83.1'i Fiedler 1-kutup üst sınırından** (`MAE_l2 = 0.025560`), yalnızca **%17.7'si en büyük özdeğer 2-kutup Jensen alt sınırından** (`MAE_ln = 0.005457`) kaynaklanır.
3. **Topluluk Ortalaması Kesin Özdeğerlerle Doğrulandı (`n = 4..14`):** Üç bağımsız motorla üretilen kesin özdeğer tablosunda, tüm `A000055(n)` ağaçları üzerinden havuzlanmış ortalama spektral sürpriz `mean_S_exact(d)` **`n = 4..14` (5.444 ağaç, 378.712 çift) boyunca 11/11 boyutta mesafe `d` ile kesin monoton azalandır**. Mutlak sürpriz `|S_exact|(d)` de 11/11 boyutta **kesin monoton artandır**.
4. **Yeni Bilimsel Bulgu — Tekil Ağaç Ters-U Rejimi ve Simpson Toplulaştırma Paradoksu:** `n = 7`'den itibaren simetrik / Fiedler-dejenereli örümcek ağaçlarda tekil ağaç mesafe profili `mean_S_T(d)` **`d* = 3` iç noktasında kesin Ters-U zirvesi** yapar (`U_inv(1..14) = 0,0,0,0,0,0,1,0,1,4,9,17,42,97`; en küçük tanık `S(2,2,2)`: `mean_S(2)=+0.084957 < mean_S(3)=+0.101171 > mean_S(4)=0`).

## 2. Kesin Özdeğer Ortalamaları Tablosu (`n = 4..10` Tam + `rank1()` Karşılaştırması)

| n | A000055 | Toplam Çift | Genel Kesin (rank1) | d=2 | d=3 | d=4 | d=5 | d=6 | d=7 | d=8 | d=9 |
|---|---|---|---|---|---|---|---|---|---|---|---| 
| 4 | 2 | 6 | -0.21405 (-0.23283) | 5: -0.12548 (-0.14803) | 1: -0.65685 (-0.65685) | - | - | - | - | - | - |
| 5 | 3 | 18 | -0.20743 (-0.24062) | 13: -0.11490 (-0.13209) | 4: -0.37909 (-0.47259) | 1: -0.72361 (-0.72361) | - | - | - | - | - |
| 6 | 6 | 60 | -0.21424 (-0.25171) | 37: -0.11485 (-0.13371) | 17: -0.31045 (-0.37767) | 5: -0.52291 (-0.60390) | 1: -0.71281 (-0.71528) | - | - | - | - |
| 7 | 11 | 165 | -0.19867 (-0.22902) | 88: -0.09204 (-0.10630) | 49: -0.24080 (-0.28530) | 22: -0.41755 (-0.47307) | 5: -0.59179 (-0.66205) | 1: -0.73698 (-0.73698) | - | - | - |
| 8 | 23 | 483 | -0.20815 (-0.23924) | 226: -0.08724 (-0.10144) | 149: -0.22114 (-0.25767) | 75: -0.39066 (-0.45170) | 26: -0.53950 (-0.59492) | 6: -0.63579 (-0.69289) | 1: -0.72983 (-0.73274) | - | - |
| 9 | 47 | 1316 | -0.20739 (-0.23829) | 545: -0.07828 (-0.09118) | 398: -0.19241 (-0.22420) | 239: -0.35056 (-0.40448) | 96: -0.48760 (-0.54977) | 31: -0.59261 (-0.65162) | 6: -0.66359 (-0.71385) | 1: -0.74223 (-0.74223) | - |
| 10 | 106 | 3816 | -0.20638 (-0.23698) | 1409: -0.07026 (-0.08262) | 1127: -0.17093 (-0.19903) | 744: -0.31601 (-0.36503) | 358: -0.44387 (-0.50259) | 133: -0.54909 (-0.60922) | 37: -0.63167 (-0.68236) | 7: -0.68022 (-0.72339) | 1: -0.73730 (-0.73992) |

## 3. Genişletilmiş Kesin Özdeğer Sayımı (`n = 11..14`, 5.246 Ek Ağaç, 372.848 Ek Çift)

| n | A000055 | Çift | d=2 | d=3 | d=4 | d=5 | d=6 | d=7 | d=8 | d=9 | d=10 | d=11 | d=12 | d=13 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 11 | 235 | 10575 | 3528: -0.06416 | 2994: -0.15476 | 2163: -0.29219 | 1164: -0.41312 | 510: -0.51826 | 165: -0.59961 | 43: -0.65748 | 7: -0.69352 | 1: -0.74483 | - | - | - |
| 12 | 551 | 30305 | 9202: -0.05861 | 8217: -0.14105 | 6311: -0.26951 | 3764: -0.38544 | 1832: -0.48955 | 706: -0.57208 | 214: -0.63169 | 50: -0.67573 | 8: -0.70106 | 1: -0.74126 | - | - | - |
| 13 | 1301 | 85866 | 23915: -0.05338 | 22177: -0.12817 | 18022: -0.24878 | 11576: -0.35951 | 6218: -0.46249 | 2679: -0.54516 | 953: -0.60738 | 260: -0.65398 | 57: -0.68749 | 8: -0.70848 | 1: -0.74631 | - |
| 14 | 3159 | 246102 | 63384: -0.04910 | 60684: -0.11795 | 51402: -0.23127 | 35250: -0.33719 | 20394: -0.43862 | 9752: -0.52207 | 3880: -0.58657 | 1257: -0.63545 | 324: -0.67022 | 65: -0.69761 | 9: -0.71249 | 1: -0.74361 |

## 4. Yeniden Üretim
- `python3 -O tools/konu12_blg_1bba2187_exact_spectral_surprise_20261222.py --max-n 13`
- `python3 -O -m unittest discover -s tests`
- `formal/Konu12Blg1bba2187ExactSpectralAudit20261222.lean`
