#!/bin/bash
# Runs the README examples (visibility queries on the bundled potholes map) headless.
# Text output goes to the console, PDF drawings to $TRIVIS_WORK (default: a temporary folder).
set -euo pipefail
EX=/opt/trivis/build-Release/examples
OUT="${TRIVIS_WORK:-$(mktemp -d)}"
mkdir -p "${OUT}"
"${EX}/vis_2point" --out-dir "${OUT}"
"${EX}/vis_2point" --shoot-ray --out-dir "${OUT}"
"${EX}/vis_region" --vis-radius 8 --sample-arc-edges 0.1 --to-polygon --out-dir "${OUT}"
"${EX}/vis_vertices" --reflex-only --out-dir "${OUT}"
"${EX}/vis_graph" --reflex-only --vis-radius 6 --out-dir "${OUT}"
echo "[examples] drawings written to ${OUT}:"
ls "${OUT}"
