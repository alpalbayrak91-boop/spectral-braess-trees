#!/usr/bin/env bash
# Kuantum Braess sayımı, ağaçlar n = 14..15 (ve istenirse 16): Colab'da koşulacak (başlatma kararı Alp'te).
# Gereken: nauty (apt-get install -y nauty), python3 + numpy networkx python-flint,
# ilk makalenin deposu (scripts/certify_census.py senkronizasyon etiketinin kesin kısmı için):
#   git clone https://github.com/alpalbayrak91-boop/spectral-braess-trees repo
# Kullanım (bu dizinden):  BRAESS_REPO=$PWD/repo bash run_colab.sh 14 15 4
# Son argüman: parça sayısı (nauty res/mod); parçalar paralel koşar, sonra birleştirilir.
set -euo pipefail
NMIN=${1:-14}; NMAX=${2:-15}; PARTS=${3:-4}
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$HERE"
for n in $(seq "$NMIN" "$NMAX"); do
  pids=()
  for r in $(seq 0 $((PARTS - 1))); do
    QB_PART="$r/$PARTS" python3 qbraess.py trees "$n" "$n" > "../data/log_trees_${n}_p${r}.txt" 2>&1 &
    pids+=($!)
  done
  for p in "${pids[@]}"; do wait "$p"; done
  out=$(printf "../data/trees_n%02d.csv.gz" "$n")
  first=1
  : > "${out%.gz}"
  for r in $(seq 0 $((PARTS - 1))); do
    f=$(printf "../data/trees_n%02d_p%dof%d.csv.gz" "$n" "$r" "$PARTS")
    if [ $first -eq 1 ]; then zcat "$f" >> "${out%.gz}"; first=0; else zcat "$f" | tail -n +2 >> "${out%.gz}"; fi
  done
  gzip -f "${out%.gz}"
done
python3 analyze.py trees 3 "$NMAX"
