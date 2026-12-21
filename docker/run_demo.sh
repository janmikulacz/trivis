#!/bin/bash
# Headless reproduction of the TriVis performance evaluation (paper Tables I and II).
# Runs the upstream scripts performance/test_all.bash, eval_all.bash and results/process1.py in a
# work folder, then compares the summary with the paper (docker/compare_results.py).
set -euo pipefail

ROOT=/opt/trivis
FAST_MAX_POINTS="${FAST_MAX_POINTS:-1000}"   # TriVis, CGAL-TEA-CE, CGAL-TEA-CI
SLOW_MAX_POINTS="${SLOW_MAX_POINTS:-100}"    # CGAL-RSA-CE, CGAL-RSA-CI, VisiLibity1
WORK="${TRIVIS_WORK:-$(mktemp -d)}"
mkdir -p "${WORK}/performance/outputs" "${WORK}/performance/results/csv"
ln -sfn "${ROOT}/build-Release" "${WORK}/build-Release"
for f in maps.txt eval_all.bash; do
  ln -sfn "${ROOT}/performance/${f}" "${WORK}/performance/${f}"
done
# Query-point sets (default: all six from point_sets.txt; POINT_SETS="In" for a quick timing run).
if [ -n "${POINT_SETS:-}" ]; then
  tr ' ' '\n' <<< "${POINT_SETS}" > "${WORK}/performance/point_sets.txt"
else
  cp "${ROOT}/performance/point_sets.txt" "${WORK}/performance/point_sets.txt"
fi
# Upstream eval_all.bash reads 'points_sets.txt', but the tracked file is 'point_sets.txt'.
cp "${WORK}/performance/point_sets.txt" "${WORK}/performance/points_sets.txt"
cp "${ROOT}/performance/results/process1.py" "${WORK}/performance/results/"

# Parametrised copy of the upstream test_all.bash (frameworks, CGAL algorithms and point count from the environment).
patched="${WORK}/performance/test_selected.bash"
sed -e 's/^max_points=1000$/max_points="${MAX_POINTS}"/' \
    -e 's/^test_frameworks=(.*)$/read -ra test_frameworks <<< "${FRAMEWORKS}"/' \
    -e 's/^cgal_algorithms=(.*)$/read -ra cgal_algorithms <<< "${CGAL_ALGORITHMS}"/' \
    "${ROOT}/performance/test_all.bash" > "${patched}"
if [ "$(grep -c -E 'MAX_POINTS|FRAMEWORKS|CGAL_ALGORITHMS' "${patched}")" -ne 3 ]; then
  echo "[demo] could not parametrise test_all.bash"; echo "[demo] RESULT: FAIL"; exit 1
fi

cd "${WORK}/performance"
echo "[demo] work folder: ${WORK}"
if [ "${SKIP_TESTS:-0}" != "1" ]; then
echo "[demo] TriVis, CGAL-TEA-CE, CGAL-TEA-CI: ${FAST_MAX_POINTS} points per map and set"
start=$(date +%s)
MAX_POINTS="${FAST_MAX_POINTS}" FRAMEWORKS="trivis cgal" CGAL_ALGORITHMS="triangular_expansion" \
  bash test_selected.bash > test_fast.log 2>&1
echo "[demo]   done in $(( $(date +%s) - start )) s"
echo "[demo] CGAL-RSA-CE, CGAL-RSA-CI, VisiLibity1: ${SLOW_MAX_POINTS} points per map and set"
start=$(date +%s)
MAX_POINTS="${SLOW_MAX_POINTS}" FRAMEWORKS="cgal visilibity" CGAL_ALGORITHMS="rotational_sweep" \
  bash test_selected.bash > test_slow.log 2>&1
echo "[demo]   done in $(( $(date +%s) - start )) s"
fi
echo "[demo] crash/timeout restarts logged by test_all.bash: $(cat test_fast.log test_slow.log | grep -c '^Crashed at point' || true)"

echo "[demo] evaluating against CGAL-TEA-CE (eval_all.bash)"
bash eval_all.bash > eval.log 2>&1
cd results
micromamba run -n datatable python process1.py > process.log 2>&1
micromamba run -n datatable python "${ROOT}/docker/compare_results.py" \
  --ours results.csv --authors "${ROOT}/performance/results/authors_results.csv" \
  --fast-points "${FAST_MAX_POINTS}" --slow-points "${SLOW_MAX_POINTS}"
