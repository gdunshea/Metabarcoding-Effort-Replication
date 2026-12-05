#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Build the styled "Signal or Noise" results-synthesis HTML from markdown.
#
# Your markdown content is unchanged — all the layout/figure-size fixes live
# in style.html (the stylesheet) and after.html (the click-to-zoom + TOC
# scroll-spy script). This just wires them into your existing pandoc call.
#
# Files expected in the same directory:
#   <INPUT>.md      your source markdown
#   style.html      the custom <style> block  (overrides pandoc defaults)
#   after.html      zoom overlay + JS
#   Figures/        your PNG/SVG figures (referenced relatively in the md)
#
# Usage:   ./build.sh            # uses default INPUT below
#          ./build.sh paper.md   # or pass the markdown file explicitly
# ---------------------------------------------------------------------------
set -euo pipefail

INPUT="${1:-methods_paper_results_synthesis_v8.md}"   # default: the current results synthesis
OUTPUT="${INPUT%.*}.html"

pandoc "$INPUT" \
  --standalone \
  --toc \
  --toc-depth=2 \
  --mathjax=https://cdn.jsdelivr.net/npm/mathjax@4/tex-chtml.js \
  --include-in-header=style.html \
  --include-after-body=after.html \
  -o "$OUTPUT"

echo "Wrote $OUTPUT  (keep it next to the Figures/ folder)"

# --- Optional: one self-contained file (figures + CSS baked in) ------------
# Produces a single .html you can email/move anywhere with no Figures/ folder.
# Requires pandoc >= 3.0 (use --self-contained on older versions).
#
# pandoc "$INPUT" \
#   --standalone --toc --toc-depth=2 \
#   --mathjax=https://cdn.jsdelivr.net/npm/mathjax@4/tex-chtml.js \
#   --include-in-header=style.html \
#   --include-after-body=after.html \
#   --embed-resources \
#   -o "${INPUT%.*}.standalone.html"
