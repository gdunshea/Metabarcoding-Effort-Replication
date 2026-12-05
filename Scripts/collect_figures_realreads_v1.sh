#!/usr/bin/env bash
# =============================================================================
# collect_figures_realreads_v1.sh
#
# Copies the figures written by Monte_Carlo_summarise_realreads_v1.R into
# Figures/ under the names used in the results document.
#
#   <ROOT>/summaries_v1/depth_<depth>/<family>/figures/
#       01_inference_matrix.png                -> realreads_<depth>_<family>_detection_matrix.png
#       02_detection_curves_by_hypothesis.png  -> realreads_<depth>_<family>_detection_by_plants.png
#       05_effect_size_R2_habitat.png          -> realreads_<depth>_<family>_habitat_R2.png
#   depth folders: depth_native -> "native", depth_004000 -> "4000reads"
#   families:      rarefied, rclr
#
# USAGE (from the repo root)
#   bash Scripts/collect_figures_realreads_v1.sh            # reads Processed_data/MonteCarlo_realreads_v1
#   bash Scripts/collect_figures_realreads_v1.sh <ROOT>     # or another output root
# =============================================================================
set -euo pipefail

ROOT="${1:-Processed_data/MonteCarlo_realreads_v1}"
OUT="Figures"
mkdir -p "$OUT"

n=0
for pair in "depth_native:native" "depth_004000:4000reads"; do
  folder="${pair%%:*}"; tag="${pair##*:}"
  for fam in rarefied rclr; do
    src="$ROOT/summaries_v1/$folder/$fam/figures"
    if [ ! -d "$src" ]; then echo "not found: $src" >&2; exit 1; fi
    cp "$src/01_inference_matrix.png"               "$OUT/realreads_${tag}_${fam}_detection_matrix.png"
    cp "$src/02_detection_curves_by_hypothesis.png" "$OUT/realreads_${tag}_${fam}_detection_by_plants.png"
    cp "$src/05_effect_size_R2_habitat.png"         "$OUT/realreads_${tag}_${fam}_habitat_R2.png"
    n=$((n + 3))
  done
done
echo "Copied $n figures to $OUT/"
