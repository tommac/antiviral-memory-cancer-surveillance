"""Tests of design limits and aggregate statistical computations."""

import json
from collections import Counter
from itertools import combinations, product
from unittest import TestCase

import numpy as np
from scipy.stats import binom

from planning import observed, thresholds
from reproduce import clinical, combined, holm, margin_counts
from sources import headers, panel, response_counts, site_totals
from support import ROOT

DATA = json.loads((ROOT / "data/summary.json").read_text())


class TestAnalysis(TestCase):
    def test_genotypes(self):
        self.assertIsNone(panel("NA"))
        self.assertEqual(panel("0"), set())
        self.assertEqual(panel("A3,G4"), set())
        self.assertEqual(panel("B17 B23,B98"), {"17", "98"})
        for invalid in ("", "NA,B8", "0,B8", "b17", "B17,B999", "B8,B8", "B8 B17"):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                panel(invalid)

    def test_specimen_order(self):
        h = ["subject", "Is the Patient Transplant or Nontransplant?", "group"]
        h.extend(
            "HPV Genotype in " + s for s in ("Skin SCC", "Skin Wart", "Eyebrow Hair")
        )
        h.extend(f"T Cell ELISpot SFU/10 6 (HPV {n} E6/E7)" for n in (8, 17, 49, 98))
        headers(h)
        for i, j in ((3, 4), (4, 5), (6, 7), (8, 9)):
            swapped = h.copy()
            swapped[i], swapped[j] = swapped[j], swapped[i]
            with self.assertRaises(ValueError):
                headers(swapped)

    def test_full_response_check(self):
        types = ("8", "17", "49", "98")
        groups = [("Transplant", 28, [2, 8, 1, 4]), ("Nontransplant", 10, [1, 2, 2, 0])]
        rows = [
            (label, [None] * 3, {t for t, n in zip(types, counts) if i < n})
            for label, size, counts in groups
            for i in range(size)
        ]
        table = [["", "OTR With SCC (n = 28)", "Non-OTR With SCC (n = 10)"]]
        for k, t in enumerate(types):
            table.extend(
                [
                    [f"HPV {t}, n (%)"],
                    ["0 – 10", *[str(size - counts[k]) for _, size, counts in groups]],
                    [">10", *[str(counts[k]) for _, _, counts in groups]],
                ]
            )
        self.assertEqual(response_counts(table, rows), [g[2] for g in groups])
        table[3][1] = "3"
        with self.assertRaisesRegex(ValueError, "disagree"):
            response_counts(table, rows)
        table[3][0] = ">=10"
        with self.assertRaisesRegex(ValueError, "threshold"):
            response_counts(table, rows)

    def test_eligible_any_site(self):
        groups = DATA["hpv"]["any_scc_tested"]["groups"]
        self.assertEqual(margin_counts(groups[0]), {2: 6, 3: 13})
        self.assertEqual(margin_counts(groups[1]), {0: 5})
        self.assertEqual(combined(groups), {2: 30, 3: 65})

    def test_site_denominators(self):
        rows = [
            ("Transplant", [set(), {"17"}, {"17"}], {"17"}),
            ("Transplant", [None, {"17"}, None], {"17"}),
            ("Nontransplant", [None, None, None], {"8"}),
        ]
        self.assertEqual(site_totals(rows, [0]), [1, 0, 1, 0, 0])
        self.assertEqual(site_totals(rows, [0, 1, 2]), [2, 2, 2, 2, 2])
        self.assertEqual(
            site_totals(rows, [0, 1, 2], require_scc=True), [1, 1, 1, 1, 1]
        )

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


class TestConditionalModels(TestCase):
    def test_reweighting(self):
        from resolution import ratio_for_tail

        gamma = ratio_for_tail(36, 10)
        self.assertAlmostEqual(10 / (10 + 26 * gamma), 0.05)
        with self.assertRaises(ValueError):
            ratio_for_tail(95, 95)

    def test_profile_permutation(self):
        from resolution import responders

        g = DATA["hpv"]["any"]["groups"][0]
        # Choose the two responders lacking HPV17 among nine, with the first
        # four positions as opportunities. Row order has no effect.
        expected = Counter(
            4 - len(set(cols) & set(range(4))) for cols in combinations(range(9), 2)
        )
        self.assertEqual(responders(g), expected)
