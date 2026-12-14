"""Exact counts of matched assignments and feasible viral type matches."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import prod

from scipy.stats import binomtest

from charts import count_plot
from planning import scenarios
from reliability import examples
from sources import rebuild
from support import main, table


def margin_counts(group):
    """Assign type columns to labeled rows given grouped breadth and opportunity.
    Individuals with no response do not contribute choices. Among possible
    matches, all target sets here are singleton HPV17 (column index one).
    """
    counts = group["breadth"]
    opps = group["opportunities"]
    totals = group["totals"]
    assert len(counts) == len(opps) == 5 and len(totals) == 4
    assert sum(totals) == sum(i * n for i, n in enumerate(counts))
    rows = []
    for size, (n, m) in enumerate(zip(counts, opps)):
        assert 0 <= m <= n
        if size:
            rows.extend([(size, True)] * m + [(size, False)] * (n - m))

    @lru_cache(None)
    def assign(i, left):
        if i == len(rows):
            return Counter() if any(left) else Counter({0: 1})
        if max(left) > len(rows) - i:
            return Counter()
        width, eligible = rows[i]
        out = Counter()
        for cols in combinations([k for k, n in enumerate(left) if n > 0], width):
            rem = tuple(v - int(k in cols) for k, v in enumerate(left))
            for hits, n in assign(i + 1, rem).items():
                out[hits + int(eligible and 1 in cols)] += n
        return out

    result = assign(0, tuple(totals))
    if not result:
        raise ValueError("Incompatible margins")
    return result


def combined(groups):
    d = Counter({0: 1})
    for g in groups:
        tmp = Counter()
        for h, n in margin_counts(g).items():
            for k, m in d.items():
                tmp[h + k] += m * n
        d = tmp
    return d


def holm(ps):
    result = [0.0] * len(ps)
    bound = 0.0
    for rank, i in enumerate(sorted(range(len(ps)), key=lambda k: ps[k])):
        bound = max(bound, min(1.0, (len(ps) - rank) * ps[i]))
        result[i] = bound
    return result


def clinical(e):
    n = prod(e["sizes"])
    ties = prod(e["median_minima"])
    out = [["all", "positive_median", "none", ties, n, min(1, 2 * ties / n)]]
    # The observed fraction in the case is uniquely smallest in every set.
    # Thus exactly one assignment is at least as extreme in any retained subset.
    for label, ways, counts in [
        ("all", n, e["all_sets"]),
        ("biopsy", 4**3 * 3, e["biopsy_sets"]),
    ]:
        for key, m in zip(
            ["none", "HIV_RNA", "CD4", "visits", "HIV_RNA+CD4", "HIV_RNA+CD4+visits"],
            [ways] + counts,
        ):
            out.append([label, "positive_fraction", key, 1, m, min(1, 2 / m)])
    return out


def analyze(d):
    e = d["ebv"]
    out = {}
    out["results/ebv_sets.csv"] = table(
        "size case_fraction min_control_fraction mean_control_fraction",
        e["set_summaries"],
    )
    out["results/hpv_sites.csv"] = table(
        "site tested panel_dna responders opportunities matches",
        [
            [k, *d["hpv"]["sites"][k]]
            for k in ("scc", "wart", "eyebrow", "any_scc_tested", "any")
        ],
    )
    rows = clinical(e)
    out["results/ebv.csv"] = table(
        "sets score preserve directional_tail assignments doubled_p", rows
    )
    a, b = Fraction(e["case_rate"]), Fraction(e["control_rate"])
    out["results/visit_rates.csv"] = table(
        "case_rate control_rate gap_points", [[a, b, 100 * (b - a)]]
    )
    matches = []
    for site in ["any", "scc", "any_scc_tested"]:
        rec = d["hpv"][site]
        dist = combined(rec["groups"])
        n = sum(dist.values())
        obs = rec["observed"]
        assert dist[obs] > 0
        for k, m in sorted(dist.items()):
            matches.append(
                [
                    site,
                    obs,
                    k,
                    m,
                    n,
                    m / n,
                    sum(v for j, v in dist.items() if j >= k) / n,
                ]
            )
    fields = "site observed possible_matches tables total probability upper_tail"
    out["results/hpv.csv"] = table(
        fields, [r for r in matches if r[0] != "any_scc_tested"]
    )
    out["results/hpv_eligibility.csv"] = table(
        fields, [r for r in matches if r[0] == "any_scc_tested"]
    )
    if "markers" in d:
        spatial = []
        for method in ["Q3", "rescaled"]:
            records = d["markers"][method]
            ps = [
                binomtest(p, p + q).pvalue if p + q else 1
                for marker, p, q, t, equal in records
            ]
            for rec, p, adjusted in zip(records, ps, holm(ps)):
                spatial.append([method, *rec, p, adjusted])
        out["results/spatial.csv"] = table(
            "scale marker higher lower ties lower_with_identical_QC sign_p holm_p",
            spatial,
        )
        out["results/design.csv"] = table(
            "assumed_OR discordance error observed_OR pairs_for_80pct power_at_threshold",
            scenarios(),
        )
    out["figures/type_matches.svg"] = count_plot(
        "Possible HPV type matches",
        "Any tissue, response breadth and type frequencies fixed",
        [
            (f"{k} matches" + (" (observed)" if k == o else ""), m)
            for site, o, k, m, n, p, t in matches
            if site == "any"
        ],
        3500,
        None,
        "Number of eligible tables  /  6,564 possible assignments",
    )
    out["figures/case_assignments.svg"] = count_plot(
        "Case assignments still possible",
        "Six matched sets, preserving clinical rank totals",
        [
            ("All assignments", rows[1][4]),
            ("HIV RNA", rows[2][4]),
            ("CD4 count", rows[3][4]),
            ("Both clinical measures", rows[5][4]),
            ("Both and visit count", rows[6][4]),
        ],
        2400,
        None,
        "A smaller reference set limits the resolution of an exact test.",
    )
    out["results/reliability.csv"] = examples()
    return out


if __name__ == "__main__":
    main(rebuild, analyze)
