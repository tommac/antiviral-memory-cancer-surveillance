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
    def test_hpv(self):
        records = results("hpv")
        for key, expected, observed in [
            ("any", {2: 372, 3: 3144, 4: 3048}, 3),
            ("scc", {0: 95}, 0),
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
            n = sum(counts.values())
            for r in rows:
                k = int(r["possible_matches"])
                self.assertEqual(
                    (int(r["observed"]), int(r["tables"]), int(r["total"])),
                    (observed, counts[k], n),
                )
                tail = sum(m for j, m in counts.items() if j >= k) / n
                self.assertAlmostEqual(float(r["upper_tail"]), tail)
                self.assertGreater(tail, 0.05)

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
