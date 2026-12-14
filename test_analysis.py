"""Tests of design limits and aggregate statistical computations."""

import json
from collections import Counter
from itertools import combinations, product
from unittest import TestCase

import numpy as np
from planning import observed, thresholds
from reproduce import clinical, combined, holm, margin_counts
from scipy.stats import binom
from support import ROOT

DATA = json.loads((ROOT / "data/summary.json").read_text())


class TestAnalysis(TestCase):
    def test_matched_tail(self):
        rows = clinical(DATA["ebv"])
        self.assertEqual(rows[0][3:5], [8, 4**4 * 3**2])
        self.assertEqual(rows[1][3:5], [1, 2304])
        self.assertAlmostEqual(rows[5][-1], 2 / 18)
        self.assertEqual(rows[7][4], 192)

    def test_grouped_enumeration(self):
        # Enumerate by columns rather than by rows on a synthetic example.
        group = {
            "breadth": [1, 2, 1, 0, 0],
            "opportunities": [0, 1, 1, 0, 0],
            "totals": [1, 2, 1, 0],
        }
        expected = Counter()
        for cols in product(
            *(list(combinations(range(3), n)) for n in group["totals"])
        ):
            if [sum(i in c for c in cols) for i in range(3)] == [1, 1, 2]:
                expected[len(set(cols[1]) & {0, 2})] += 1
        self.assertEqual(margin_counts(group), expected)

    def test_published_limits(self):
        d = combined(DATA["hpv"]["any"]["groups"])
        self.assertEqual(d, {2: 372, 3: 3144, 4: 3048})
        self.assertGreater(d[max(d)] / sum(d.values()), 0.46)
        self.assertEqual(combined(DATA["hpv"]["scc"]["groups"]), {0: 95})

    def test_holm(self):
        np.testing.assert_allclose(
            holm([0.8, 0.01, 0.02, 0.02]), [0.8, 0.04, 0.06, 0.06]
        )
        self.assertTrue(all(sum(r[1:4]) == 17 for r in DATA["markers"]["Q3"]))

    def test_synthetic_power(self):
        self.assertAlmostEqual(observed(0.5, 0.4, 0)[1], 1 / 3)
        rows = list(thresholds([0.5], [0.4], [0, 0.1, 0.2], maximum=600))
        self.assertEqual([r[4] for r in rows], [186, 314, 589])
        for t, d, e, odds, n, power in rows:
            # Check the binomial mixture independently at n and n-1.
            p = d * (1 - 2 * e) ** 2 + 2 * e * (1 - e)
            q = odds / (1 + odds)
            for size in [n - 1, n]:
                m = np.arange(size + 1)
                upper = binom.isf(0.025, m, 0.5).astype(int)
                powers = binom.sf(upper, m, q) + binom.cdf(m - upper - 1, m, q)
                value = np.dot(binom.pmf(m, size, p), powers)
                self.assertEqual(value >= 0.8, size == n)
                if size == n:
                    self.assertAlmostEqual(value, power)

    def test_synthetic_repeat_errors(self):
        import csv

        from reliability import examples

        rows = list(csv.DictReader(examples().splitlines()))
        self.assertEqual(len(rows), 12)
        for r in rows:
            if float(r["persistent_share"]) == 0:
                self.assertAlmostEqual(
                    float(r["repeat_gap"]), float(r["imposed_effect"])
                )
