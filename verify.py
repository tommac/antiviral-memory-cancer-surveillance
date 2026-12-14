"""Independent offline check of grouped calculations with the standard library.

Use reproduce.py --check --sources for the original clinical rank totals,
visit ordering and genotype extraction. No individual profiles are needed here.
"""

import csv
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import prod
from pathlib import Path
from statistics import mean
from unittest import TestCase, main

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "data/summary.json").read_text())


def results(name):
    with (ROOT / "results" / (name + ".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def enumerate_columns(group):
    """Independently assign three columns. Row sums determine column four."""
    sizes, targets = [], set()
    for size, (n, m) in enumerate(
        zip(group["breadth"], group["opportunities"], strict=True)
    ):
        if not 0 <= m <= n or (size == 0 and m):
            raise ValueError("Invalid target counts")
        if size:
            targets.update(range(len(sizes), len(sizes) + m))
            sizes.extend([size] * n)
    totals = group["totals"]
    if sum(totals) != sum(sizes):
        raise ValueError("Inconsistent margins")
    choices = [combinations(range(len(sizes)), n) for n in totals[:3]]
    counts = Counter()
    for first, hpv17, third in product(*choices):
        remaining = sizes.copy()
        for i in first + hpv17 + third:
            remaining[i] -= 1
        if all(v in (0, 1) for v in remaining) and sum(remaining) == totals[3]:
            counts[len(targets.intersection(hpv17))] += 1
    return counts


class Check(TestCase):
    def test_resolution(self):
        from resolution import check, limits, ratio_for_tail, responders

        check()
        group = DATA["hpv"]["any"]["groups"][0]
        self.assertEqual(responders(group), {2: 6, 3: 20, 4: 10})
        self.assertEqual(ratio_for_tail(6564, 3048), Fraction(4826, 293))
        self.assertEqual(ratio_for_tail(6564, 6192), Fraction(9804, 31))
        counts = {2: 372, 3: 3144, 4: 3048}
        mle, lo, hi = limits(counts)
        for r, k, target in [(mle, 0, 3), (lo, 1, 0.025), (hi, 2, 0.025)]:
            mass = {j: m * r**j for j, m in counts.items()}
            moments = [
                sum(j * v for j, v in mass.items()),
                mass[3] + mass[4],
                mass[2] + mass[3],
            ]
            self.assertAlmostEqual(moments[k] / sum(mass.values()), target, places=10)

    def test_hpv(self):
        records = results("hpv") + results("hpv_eligibility")
        for key, expected, observed in [
            ("any", {2: 372, 3: 3144, 4: 3048}, 3),
            ("scc", {0: 95}, 0),
            ("any_scc_tested", {2: 30, 3: 65}, 2),
        ]:
            hpv = DATA["hpv"][key]
            self.assertEqual(hpv["observed"], observed)
            a, b = map(enumerate_columns, hpv["groups"])
            counts = Counter()
            for i, j in product(a, b):
                counts[i + j] += a[i] * b[j]
            self.assertEqual(counts, expected)
            rows = [r for r in records if r["site"] == key]
            self.assertEqual(len(rows), len(expected))
            self.assertEqual({int(r["possible_matches"]) for r in rows}, set(expected))
            n = sum(counts.values())
            for r in rows:
                k = int(r["possible_matches"])
                self.assertEqual(
                    (int(r["observed"]), int(r["tables"]), int(r["total"])),
                    (observed, counts[k], n),
                )
                tail = sum(m for j, m in counts.items() if j >= k) / n
                self.assertAlmostEqual(float(r["upper_tail"]), tail)
                self.assertAlmostEqual(float(r["probability"]), counts[k] / n)
                self.assertGreater(tail, 0.05)

    def test_site_counts(self):
        observed = {
            r["site"]: [
                int(r[k])
                for k in (
                    "tested",
                    "panel_dna",
                    "responders",
                    "opportunities",
                    "matches",
                )
            ]
            for r in results("hpv_sites")
        }
        self.assertEqual(observed, DATA["hpv"]["sites"])
        self.assertEqual(observed["scc"], [27, 2, 10, 0, 0])
        self.assertEqual(observed["eyebrow"], [24, 7, 13, 3, 2])
        self.assertEqual(observed["wart"], [10, 2, 4, 1, 1])
        self.assertEqual(observed["any_scc_tested"], [27, 9, 10, 3, 2])
        self.assertEqual(observed["any"], [30, 10, 13, 4, 3])
        self.assertEqual(DATA["hpv"]["full_counts"], [[2, 8, 1, 4], [1, 2, 2, 0]])
        for scc, restricted in zip(
            DATA["hpv"]["scc"]["groups"],
            DATA["hpv"]["any_scc_tested"]["groups"],
            strict=True,
        ):
            self.assertEqual(scc["breadth"], restricted["breadth"])
            self.assertEqual(scc["totals"], restricted["totals"])
        for key in ("scc", "any", "any_scc_tested"):
            groups = DATA["hpv"][key]["groups"]
            self.assertEqual(sum(sum(g["breadth"]) for g in groups), observed[key][0])
            self.assertEqual(
                sum(sum(g["breadth"][1:]) for g in groups), observed[key][2]
            )
            self.assertEqual(
                sum(sum(g["opportunities"]) for g in groups), observed[key][3]
            )
            self.assertEqual(DATA["hpv"][key]["observed"], observed[key][4])

    def test_set_contrasts(self):
        e = DATA["ebv"]
        sets = results("ebv_sets")
        self.assertEqual(
            [
                [
                    int(r["size"]),
                    r["case_fraction"],
                    r["min_control_fraction"],
                    r["mean_control_fraction"],
                ]
                for r in sets
            ],
            e["set_summaries"],
        )
        sizes = [int(r["size"]) for r in sets]
        self.assertEqual(sorted(sizes), e["sizes"])
        cases = [Fraction(r["case_fraction"]) for r in sets]
        lows = [Fraction(r["min_control_fraction"]) for r in sets]
        controls = [Fraction(r["mean_control_fraction"]) for r in sets]
        self.assertEqual(sum(c > 0 for c in cases), 1)
        self.assertEqual(mean(cases), Fraction(1, 54))
        self.assertEqual(mean(controls), Fraction(4781, 5940))
        self.assertEqual(mean(cases), Fraction(e["case_rate"]))
        self.assertEqual(mean(controls), Fraction(e["control_rate"]))
        # Each alternative strictly increases case sum and reduces the gap.
        for n, c, lo, avg in zip(sizes, cases, lows, controls, strict=True):
            self.assertTrue(0 <= c < lo <= avg <= 1)
            self.assertGreater(Fraction(n, n - 1) * (lo - c), 0)

    def test_matched_sets(self):
        e = DATA["ebv"]
        n = prod(e["sizes"])
        self.assertEqual(n, 4**4 * 3**2)
        ties = prod(e["median_minima"])
        self.assertEqual(ties, 8)
        self.assertEqual(e["all_sets"], [138, 230, 174, 18, 3])
        self.assertEqual(e["biopsy_sets"], [19, 24, 10, 3, 2])
        denominators = [n, n] + e["all_sets"] + [192] + e["biopsy_sets"]
        for i, (r, m) in enumerate(zip(results("ebv"), denominators, strict=True)):
            self.assertEqual(int(r["assignments"]), m)
            tail = ties if i == 0 else 1
            self.assertEqual(int(r["directional_tail"]), tail)
            self.assertAlmostEqual(float(r["doubled_p"]), min(1, 2 * tail / m))
        gap = 100 * (Fraction(e["control_rate"]) - Fraction(e["case_rate"]))
        self.assertEqual(gap, Fraction(865, 11))
        self.assertAlmostEqual(
            float(results("visit_rates")[0]["gap_points"]), float(gap)
        )


if __name__ == "__main__":
    main(verbosity=2)
