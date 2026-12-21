#!/usr/bin/env python3
"""Compare results.csv (from performance/results/process1.py) with the authors' authors_results.csv.

Prints Table I (runtime behaviour, % of queries) and Table II (times, In set) side by side
and a final '[demo] RESULT: PASS|FAIL' line. Pass criterion (fixed before the first run):
  C1  TriVis: 0 % Crash, Inf, Diff and A0R1 in every point set;
  C2  TriVis Overall %Same within 0.5 percentage points of the authors' value;
  C3  mean query time on the In set: CGAL-TEA-CE / TriVis >= 10 (paper: 142 / 9 us).
"""
import argparse
import csv
import sys

TABLE1 = [
    ("Crash", "%crashed"), ("Inf", "%timeout"), ("NoRef", "%gt_unavailable"), ("Null", "%n_gt_ok"),
    ("A0R1", "%n_gt_found"), ("A1R0", "%f_gt_not_found"), ("Same", "%f_gt_ok"),
    ("Weak", "%f_gt_err_weakly_simple"), ("Snap", "%f_gt_err_snap"), ("Diff", "%f_gt_err_other"),
]
FAST = ("CGAL-TEA-CE", "CGAL-TEA-CI", "TriVis")


def load(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return {(r["points"], r["algorithm"]): r for r in csv.DictReader(fh)}


def num(row, key):
    value = row.get(key, "") if row else ""
    try:
        return float(value)
    except ValueError:
        return 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ours", required=True)
    ap.add_argument("--authors", required=True)
    ap.add_argument("--fast-points", type=int, default=1000)
    ap.add_argument("--slow-points", type=int, default=1000)
    args = ap.parse_args()
    ours, auth = load(args.ours), load(args.authors)

    print("\nTable I - runtime behaviour [% of queries], ours / paper (authors_results.csv)")
    print(f"{'points':8s}{'method':13s}{'nq':>7s} " + " ".join(f"{n:>15s}" for n, _ in TABLE1))
    for key in auth:
        if key not in ours:
            print(f"{key[0]:8s}{key[1]:13s}  missing in our results")
            continue
        o, a = ours[key], auth[key]
        cells = " ".join(f"{num(o, c):7.3f}/{num(a, c):7.3f}" for _, c in TABLE1)
        print(f"{key[0]:8s}{key[1]:13s}{int(num(o, 'num_query')):7d} {cells}")

    print("\nTable II - In set, times in microseconds (absolute times depend on the CPU)")
    print(f"{'method':13s}{'init ours':>12s}{'init paper':>12s}{'prep ours':>11s}{'prep paper':>11s}"
          f"{'query ours':>12s}{'query paper':>12s}{'PL% ours':>9s}{'PL% paper':>10s}")
    for alg in ("CGAL-TEA-CE", "CGAL-TEA-CI", "CGAL-RSA-CE", "CGAL-RSA-CI", "VisiLibity1", "TriVis"):
        o, a = ours.get(("In", alg)), auth.get(("In", alg))
        print(f"{alg:13s}{num(o, 'time_init_mean') * 1e6:12.0f}{num(a, 'time_init_mean') * 1e6:12.0f}"
              f"{num(o, 'time_prep_mean') * 1e6:11.0f}{num(a, 'time_prep_mean') * 1e6:11.0f}"
              f"{num(o, 'time_found_mean') * 1e6:12.1f}{num(a, 'time_found_mean') * 1e6:12.1f}"
              f"{num(o, '%time_locate'):9.1f}{num(a, '%time_locate'):10.1f}")
    q = {alg: num(ours.get(("In", alg)), "time_found_mean") for alg in
         ("CGAL-TEA-CE", "CGAL-TEA-CI", "CGAL-RSA-CE", "CGAL-RSA-CI", "VisiLibity1", "TriVis")}
    qa = {alg: num(auth.get(("In", alg)), "time_found_mean") for alg in q}
    print("\nQuery-time ratios to TriVis on In (ours / paper):")
    for alg in q:
        if alg != "TriVis" and q["TriVis"] > 0 and qa["TriVis"] > 0:
            print(f"  {alg:13s} {q[alg] / q['TriVis']:9.1f} / {qa[alg] / qa['TriVis']:9.1f}")

    print(f"\nPoints per map and set: TriVis/CGAL-TEA {args.fast_points}, "
          f"CGAL-RSA/VisiLibity1 {args.slow_points} (paper: 1000)")
    sets = ("In", "BB", "Ver", "NearV", "Mid", "NearM")
    bad = [(s, n) for s in sets for n, c in TABLE1 if n in ("Crash", "Inf", "Diff", "A0R1")
           and num(ours.get((s, "TriVis")), c) > 0]
    c1 = all((s, "TriVis") in ours for s in sets) and not bad
    same_o = num(ours.get(("Overall", "TriVis")), "%f_gt_ok")
    same_a = num(auth.get(("Overall", "TriVis")), "%f_gt_ok")
    c2 = abs(same_o - same_a) <= 0.5
    ratio = q["CGAL-TEA-CE"] / q["TriVis"] if q["TriVis"] > 0 else 0.0
    c3 = ratio >= 10.0
    print(f"[demo] C1 TriVis no Crash/Inf/Diff/A0R1 in any set: {'PASS' if c1 else 'FAIL'} {bad}")
    print(f"[demo] C2 TriVis Overall %Same {same_o:.2f} vs paper {same_a:.2f} (|diff| <= 0.5): "
          f"{'PASS' if c2 else 'FAIL'}")
    print(f"[demo] C3 In query time CGAL-TEA-CE/TriVis = {ratio:.1f} (>= 10; paper "
          f"{qa['CGAL-TEA-CE'] / qa['TriVis']:.1f}): {'PASS' if c3 else 'FAIL'}")
    ok = c1 and c2 and c3
    print(f"[demo] RESULT: {'PASS' if ok else 'FAIL'} (TriVis Same {same_o:.2f} %, TEA-CE/TriVis {ratio:.1f}x)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
