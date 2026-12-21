---
venue: IROS
year: 2024
repo: janmikulacz__trivis
url: https://github.com/janmikulacz/trivis
commit: 57f554e
paper: "TřiVis: Versatile, Reliable, and High-Performance Tool for Computing Visibility in Polygonal Environments"
languages: C++, Bash, Python
ros: none
upstream_docker: none
replication_files: Dockerfile, .dockerignore, docker/run_demo.sh, docker/compare_results.py, docker/run_examples.sh
base_image: ubuntu:24.04
gpu_required: "no"
data: downloaded authors' benchmark maps (34 Iron Harvest maps, 3 MB zip); query points generated with the repo's gen_points (seed 42)
demo: paper's Sec. V evaluation (test_all/eval_all/process1.py) on 34 maps x 6 point sets; Table I/II compared with authors_results.csv
run_command: docker build -t osrr/janmikulacz__trivis:demo . && docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void --name osrr_trivis osrr/janmikulacz__trivis:demo
result: partial
result_detail: "Table I for TriVis, CGAL-TEA-CE, CGAL-TEA-CI on all 204,000 queries equals authors_results.csv to 3 decimals (TriVis 0 crash/Inf/Diff/A0R1, Same 73.782 %); CGAL-RSA and VisiLibity1 on 10 % of points only, within ~1 pp; In query time TEA-CE/TriVis 14.5x (paper 15.7x) in run 1 but 10.0x (below the >=10 threshold) in run 2"
fixes: eval_all.bash reads points_sets.txt but the repo has point_sets.txt (copied under both names); dataset server omits its intermediate certificate (HARICA GEANT intermediate fetched from AIA URL and verified); make -j8 replaced by make -j3; distro CGAL 5.6/Boost 1.83/GCC 13.2 instead of conda GCC 12.3/Boost 1.82; datatable 0.11.1 env via micromamba; test_all.bash parametrised (point count, methods) in a copy
image_size: 1.86 GB
build_minutes: 3
work_minutes: 220
date: "2026-12-21"
---

## Summary

TřiVis is a C++ library for visibility queries in polygons with holes. The repository contains the paper's full
evaluation pipeline (Sec. V): query-point generation, test drivers for TřiVis, four CGAL 5.6 variants and
VisiLibity1, an evaluator against CGAL-TEA-CE, a results script, and the authors' own summary
`performance/results/authors_results.csv`. I containerised the pipeline (Ubuntu 24.04, distro CGAL 5.6) with the authors'
dataset and ran it.

For TřiVis, CGAL-TEA-CE and CGAL-TEA-CI the run was complete: 34 maps x 6 point sets x 1000 points, 204,000 queries
each. Every Table I cell for these three methods equals `authors_results.csv` to three decimals, with one exception:
on the Ver set CGAL-TEA-CE logged 0.000 % crash and 0.029 % Inf, where the authors logged 0.012 % and 0.018 %. Both
are timeout/crash classifications. TřiVis never crashed or looped, and had 0 % Diff and 0 % A0R1 in every set.

The slow baselines (CGAL-RSA-CE/CI and VisiLibity1) ran on the first 100 points per map and set (10 %). Their
percentages are within about 1 pp of the authors'.

Table II, In set:

- **Run 1:** TřiVis 9.0 µs per query against 130.3 µs for CGAL-TEA-CE, a ratio of 14.5x (authors' CSV 15.7x,
  paper 142/9 µs).
- **Run 2** (In set only, host shared with another replication): ratio 10.0x, just under the >= 10 threshold. That
  run's demo printed FAIL, partly because it was deliberately limited to one point set.

The result is partial because the slow baselines were subsampled and the timing criterion failed in the second run.
The headline claims (reliability and the order-of-magnitude speed-up) were reproduced.

## Repository

- `trivis/` core library (bundled Triangle, robust predicates, Clipper2); `trivis_plus/` (Boost, Cairo); `trivis_pathfinder/`;
  `examples/`; `performance/` = the paper's evaluation; `mesh_optim/` = an earlier paper's experiments (not run).
- No upstream Dockerfile; conda environments in `conda/` (GCC 12.3, CMake 3.28.1, Boost 1.82, Cairo 1.18, CGAL 5.6, datatable 0.11.1).
- Paper: arXiv 2410.08752v2 (text extracted for the comparison). Evaluation: 34 maps, sets In, BB, Ver, NearV, Mid,
  NearM, 1000 points each; reference = CGAL-TEA-CE; behaviours Crash/Inf/NoRef/Null/A0R1/A1R0/Same/Weak/Snap/Diff (Table I); times on In (Table II).

## Steps

1. Read README, `performance/*.bash`, `*.cc`, `results/process1.py`, and the paper (Sec. V, Tables I and II).
   Triage: classic geometry, CPU only, data public, so in scope.
2. **Pass criterion, fixed before the first run** (it is written in the docstring of `docker/compare_results.py`):
   - **C1:** TřiVis shows 0 % Crash, Inf, Diff and A0R1 in every point set.
   - **C2:** TřiVis Overall %Same is within 0.5 pp of the authors' value.
   - **C3:** on the In set, mean query time CGAL-TEA-CE / TřiVis >= 10 (paper 142 / 9 µs).

   Protocol deviation, decided up front for time reasons: RSA-CE/CI and VisiLibity1 run on 100 of the 1000 points
   per map and set.
3. Dataset download: `curl: (60) SSL certificate problem: unable to get local issuer certificate`. The server sends no
   intermediate certificate. I took the AIA URL from the leaf certificate (`http://crt.harica.gr/HARICA-GEANT-TLS-R1.cer`),
   checked it with `openssl verify` against the system CA bundle (OK), and passed it with `--cacert` for this one
   download only. The zip is 3.1 MB with 35 files: 34 maps plus `potholes.txt`.
4. `Dockerfile` on `ubuntu:24.04`:
   - Distro packages libcgal-dev 5.6, Boost 1.83, Cairo 1.18, GCC 13.2 and CMake 3.28; upstream CMake needs >= 3.27.
   - micromamba 2.0.5 with the `conda/datatable.yml` environment.
   - `cmake` + `make -j3` instead of `build.bash`, which uses `make -j8`.
   - Data download as in step 3; `gen_points_all.bash` runs at build time and writes 204 point files.
   - Non-root `USER trivis`.

   The first build succeeded in about 3 minutes.
5. `docker/run_demo.sh` works in a work folder (`$TRIVIS_WORK` or `mktemp -d`). It makes a sed-parametrised copy of
   `test_all.bash` (`MAX_POINTS`, `FRAMEWORKS`, `CGAL_ALGORITHMS`) and checks that all three substitutions applied.
   It keeps upstream's timeouts and crash-resume loop, then runs `eval_all.bash`, `process1.py` and
   `docker/compare_results.py`.
6. Run 1 (all 6 sets):
   - Fast stage: 6791 s. Slow stage: 3423 s. 11,339 crash restarts in total (11,317 "crashed", 22 "timeout").
     None came from TřiVis: Table I shows 0 % crashes for it.
   - Then `eval_all.bash: line 25: points_sets.txt: No such file or directory`. This is an upstream bug: the script
     reads `points_sets.txt`, but the tracked file is `point_sets.txt`.
   - Fix: the work folder gets the list under both names. I added `SKIP_TESTS=1` to re-evaluate the existing raw
     outputs, then re-evaluated run 1 (2.7 min). Result: PASS.
7. Run 2 (`POINT_SETS=In`, `SLOW_MAX_POINTS=20`, default temporary work folder), a second timing measurement:
   34.6 min. Ratio 10.0x, so C3 FAIL. C1 and C2 also printed FAIL, but only because the other five sets were
   deliberately left out; the In-set behaviours equal the authors' values.
8. `docker/run_examples.sh` (README examples on `potholes.txt`) ran and wrote 5 PDFs.
9. Cleanup: removed the two superseded image IDs. Deleted the 1.8 GB of raw outputs from run 1 and kept the per-query
   CSVs (231 MB).

## Result

Run 1, `docker/compare_results.py` output (ours / authors_results.csv; full table in the run-1 re-evaluation log):

```
points  method            nq           Crash             Inf ...  A1R0            Same            Weak            Snap            Diff
Ver     CGAL-TEA-CE    34000   0.000/  0.012   0.029/  0.018 ...  0.000/  0.000  99.953/ 99.953  ...
NearV   TriVis         34000   0.000/  0.000   0.000/  0.000 ... 15.015/ 15.015  58.015/ 58.015   0.126/  0.126   2.403/  2.403   0.000/  0.000
Overall CGAL-TEA-CE   204000   0.000/  0.002   0.005/  0.003 ...  0.000/  0.000  74.449/ 74.449   0.000/  0.000   0.000/  0.000   0.000/  0.000
Overall CGAL-TEA-CI   204000   4.357/  4.357   0.005/  0.005 ...  0.000/  0.000  70.092/ 70.092   0.000/  0.000   0.000/  0.000   0.000/  0.000
Overall CGAL-RSA-CE    20400   3.422/  3.549   0.000/  0.000 ...  0.000/  0.000  70.412/ 70.471   0.000/  0.000   0.000/  0.000   0.461/  0.430
Overall CGAL-RSA-CI    20400   8.485/  8.423   0.000/  0.000 ...  0.000/  0.000  61.578/ 61.819   0.176/  0.144   0.000/  0.000   4.054/  4.064
Overall VisiLibity1    20400   0.000/  0.000   0.000/  0.000 ... 10.127/  9.975  63.216/ 63.198   0.299/  0.256   0.662/  0.664  10.113/ 10.331
Overall TriVis        204000   0.000/  0.000   0.000/  0.000 ... 12.097/ 12.097  73.782/ 73.782   0.266/  0.266   0.400/  0.400   0.000/  0.000

Table II - In set, times in microseconds (absolute times depend on the CPU)
method          init ours  init paper  prep ours prep paper  query ours query paper PL% ours PL% paper
CGAL-TEA-CE        722002      812776       7587       7859       130.3       139.1     50.4      50.8
CGAL-TEA-CI        593973      611192       5930       5885        86.1        88.1     62.6      64.6
CGAL-RSA-CE        770848      810195          0          0      9113.4      8845.7      1.4       0.8
CGAL-RSA-CI        626884      612835          0          0      5721.6      5220.9      1.4       1.1
VisiLibity1            72          55          0          0     13130.1     28557.4      1.7       1.2
TriVis                  1           1      16053      16084         9.0         8.8      3.3       2.6
[demo] C1 TriVis no Crash/Inf/Diff/A0R1 in any set: PASS []
[demo] C2 TriVis Overall %Same 73.78 vs paper 73.78 (|diff| <= 0.5): PASS
[demo] C3 In query time CGAL-TEA-CE/TriVis = 14.5 (>= 10; paper 15.7): PASS
[demo] RESULT: PASS (TriVis Same 73.78 %, TEA-CE/TriVis 14.5x)
```

Run 2 (In set only), Table II excerpt from the run-2 log:

```
CGAL-TEA-CE        836674      812776       8176       7859       144.7       139.1     49.4      50.8
TriVis                  1           1      17490      16084        14.5         8.8      4.5       2.6
[demo] C3 In query time CGAL-TEA-CE/TriVis = 10.0 (>= 10; paper 15.7): FAIL
```

Paper vs ours: the paper PDF is arXiv v2, and its Table I differs slightly from the repo's `authors_results.csv`.

| Quantity | Paper (Table I/II, arXiv v2) | authors_results.csv | Ours, run 1 | Ours, run 2 |
| --- | --- | --- | --- | --- |
| TřiVis Overall %Same | 73.86 | 73.782 | 73.782 | (In only: 100.000, = CSV) |
| TřiVis Overall %Crash / %Inf / %Diff | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 (In) |
| CGAL-TEA-CI Overall %Crash | 4.366 | 4.357 | 4.357 | (In: 7.176 = CSV) |
| CGAL-TEA-CI In %Crash | 7.418 | 7.176 | 7.176 | 7.176 |
| CGAL-RSA-CI Overall %Crash | 8.408 | 8.423 | 8.485 (10 % subset) | - |
| VisiLibity1 Overall %Diff | 10.26 | 10.331 | 10.113 (10 % subset) | - |
| In query time TřiVis [µs] | 9 ± 6 | 8.8 | 9.0 | 14.5 |
| In query time CGAL-TEA-CE [µs] | 142 ± 63 | 139.1 | 130.3 | 144.7 |
| Ratio TEA-CE / TřiVis | 15.8 | 15.7 | 14.5 | 10.0 (just below the >= 10 criterion) |
| Ratio RSA-CE / TřiVis | ~985 | 1000 | 1018 | 609 |
| Ratio VisiLibity1 / TřiVis | ~3158 | 3229 | 1466 | 975 |
| TřiVis prep. time [µs] | 16,303 | 16,084 | 16,053 | 17,490 |

Absolute times differ from the authors' laptop (i7-11800H): ours ran on a shared 16-core host with `--cpus=3`. Only
the ratios should be compared.

## How to reproduce

```bash
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/janmikulacz__trivis.git
cd janmikulacz__trivis
docker build -t osrr/janmikulacz__trivis:demo .
# full demo (about 3 h on 3 CPUs; raw outputs about 1.8 GB in the work folder)
mkdir -p <out> && chmod 777 <out>
docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void --name osrr_trivis \
  -e TRIVIS_WORK=/out -v <out>:/out osrr/janmikulacz__trivis:demo
# re-evaluate existing raw outputs only
docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void -e TRIVIS_WORK=/out -e SKIP_TESTS=1 -v <out>:/out osrr/janmikulacz__trivis:demo
# timing-only run on the In set (Table II), about 35 min
docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void -e POINT_SETS=In -e SLOW_MAX_POINTS=20 osrr/janmikulacz__trivis:demo
# paper's full protocol for the slow baselines too (several more hours)
docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void -e SLOW_MAX_POINTS=1000 osrr/janmikulacz__trivis:demo
# README examples
docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void osrr/janmikulacz__trivis:demo bash /opt/trivis/docker/run_examples.sh
```

## Limitations / notes

- **Slow baselines subsampled.** CGAL-RSA-CE/CI and VisiLibity1 ran on 100 of 1000 points per map and set (20,400
  queries each, not 204,000). Their behaviour percentages are within about 1 pp of the authors', but their Table I/II
  rows are not a full reproduction.
- **Run-to-run timing variation.** TřiVis's 9 µs queries are sensitive to host load. Its In-set mean was 9.0 µs in
  run 1 and 14.5 µs in run 2, with another replication's container running at the same time (load average about 3.5).
  The TEA-CE/TriVis ratio was 14.5x and then 10.0x; criterion C3 (>= 10) failed in run 2. VisiLibity1 was about 2x
  faster than on the authors' machine (13 ms vs 28.6 ms), so its ratio to TřiVis is about half the authors'. Why? Not
  confirmed: compiler (GCC 13.2 vs 12.3) or CPU.
- **CGAL-TEA-CE on Ver: 0.000 % crash / 0.029 % Inf, where the authors logged 0.012 % / 0.018 %.** `test_all.bash`
  uses wall-clock timeouts (20 s per 1000-point map run for TEA), so whether a query counts as Crash or Inf can depend
  on CPU speed. Is it the same 10 queries in both cases? Not confirmed.
- **The paper PDF (arXiv v2) and the repo's `authors_results.csv` differ slightly.** Examples: TřiVis Overall Same
  73.86 vs 73.782; CGAL-TEA-CI In crash 7.418 vs 7.176. Our run reproduces the CSV exactly for the deterministic
  methods. Criterion C2 used the CSV; against the paper the difference is 0.08 pp, also within 0.5 pp.
- **Toolchain:** distro CGAL 5.6 (the paper says 5.6), Boost 1.83 (CMake asks for >= 1.82), GCC 13.2 instead of 12.3.
  The query points are generated in-image with the repo's seed 42. The exact match of the behaviour percentages shows
  they are the same points as the authors'.
- **Crash restarts dominate the run time.** CGAL crashes restart the whole test binary with the CGAL init time of
  about 0.6–0.8 s each; 11,339 restarts make up most of the 2.8 h.
- **Upstream bug** worth reporting: `performance/eval_all.bash` reads `points_sets.txt`, but the file is
  `point_sets.txt`.
- **Data location:** the evaluation CSVs and logs from run 1 were kept on the replication host, not in this
  repository; the raw outputs were deleted. Regenerate them with the demo.

## Reviewer note (2026-12-21)

Checked: the run-1 log prints `[demo] C2 TriVis Overall %Same 73.78 vs paper 73.78 … PASS` and `[demo] RESULT: PASS (TriVis Same 73.78 %, TEA-CE/TriVis 14.5x)`; the run-2 log prints C3 `CGAL-TEA-CE/TriVis = 10.0 (>= 10; paper 15.7): FAIL` (C1/C2 FAIL there only because five of the six point sets were left out on purpose). The upstream bug is real: `performance/eval_all.bash:25` reads `points_sets.txt`, while the tracked file and `test_all.bash:24` use `point_sets.txt`.

The result stays `partial`: the behaviour tables for TriVis and both CGAL-TEA variants reproduce the authors' CSV on all 204,000 queries, but CGAL-RSA and VisiLibity1 ran on 10 % of the points, and the query-time ratio only just met the threshold in one run and missed it in the other on this shared host.
