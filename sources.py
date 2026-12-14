"""Verify licensed local copies and derive grouped statistics in memory."""

import re
from collections import Counter
from fractions import Fraction
from io import BytesIO
from itertools import product
from math import isfinite, prod
from statistics import mean, median

import numpy as np
from bs4 import BeautifulSoup
from openpyxl import load_workbook
from scipy.stats import rankdata

from support import source


def swiss(folder):
    s = source(
        folder,
        "gasser.s2",
        "009d62aad36c73483bf459aab5ce06d948404e45b6adaa230e85e90bf305d769",
    )
    xml = source(
        folder,
        "gasser.xml",
        "f2443a09899e650cb5dbdcb120213caffdaa7c7517bd88bf6c34a1e6dd8afae2",
    ).decode()
    tab = BeautifulSoup(
        re.search(r"<!-- (<table .*?</table>)", xml, re.DOTALL)[1], "html.parser"
    )
    rows = [
        [cell.get_text(" ", strip=True) for cell in tr.select("td,th")]
        for tr in tab.select("tr")
    ]
    assert "CD4" in rows[0][6] and "Viral" in rows[0][8]
    n = [int(row[-1].split()[-1]) for row in rows[1:]]
    assert len(n) == 22 and sum(n) == 105

    def split(block, intervals):
        cells = block.split(b"\x07")[7:]
        if cells.pop() != b"":
            raise ValueError("Unexpected S2 table boundary")
        columns = []
        for i in range(6):
            col = cells[i::7]
            if len(col) != intervals[-1][1]:
                raise ValueError("Unexpected S2 band height")
            records = []
            for lo, hi in intervals:
                cleaned = [c.replace(b"\xa0", b" ").strip() for c in col[lo:hi]]
                if any(c and not c.isdigit() for c in cleaned):
                    raise ValueError("Unexpected S2 response")
                v = [int(c) for c in cleaned if c]
                if v:
                    records.append(v)
            columns.append(records)
        return columns

    a, b = s[s.index(b"case 1") : s.index(b"\rTable\xa0S2")].split(b"ctrls for c1")
    cases = split(a, [(0, 10)])
    controls = split(b"ctrls for c1" + b, [(0, 11), (11, 15), (15, 19)])
    groups = []
    ranks = []
    pos = 1
    for i, (case, ctrl) in enumerate(zip(cases, controls, strict=True)):
        assert len(case) == 1 and len(ctrl) == (3 if i < 4 else 2)
        g = case + ctrl
        assert [len(v) for v in g] == n[pos - 1 : pos - 1 + len(g)]
        part = rows[pos : pos + len(g)]
        assert part[0][0].startswith("Case") and all(
            r[0].startswith("Control") for r in part[1:]
        )
        pos += len(g)
        clinical = [
            [int(r[j].split()[0].replace(",", "")) for r in part] for j in [8, 6]
        ] + [[len(z) for z in g]]
        ranks.append(np.array([rankdata(x) - 1 for x in clinical]).T)
        groups.append(g)
    assert pos == len(rows)
    frac = [[Fraction(sum(x > 0 for x in v), len(v)) for v in g] for g in groups]
    assert all(g[0] < min(g[1:]) for g in frac)
    assert all(median(g[0]) == 0 for g in groups)
    # Only the numbers of tied minimum scores enter the unconditioned tests.
    zeros = [sum(median(x) == 0 for x in g) for g in groups]

    # Verify that reweighting clinical sets cannot alter this observed extreme.
    # The score is additive across sets. Compare all 2,304 choices exactly.
    gaps = [[mean(g[:i] + g[i + 1 :]) - f for i, f in enumerate(g)] for g in frac]
    minima = Counter(map(sum, product(*frac)))
    maxima = Counter(map(sum, product(*gaps)))
    assert minima[min(minima)] == maxima[max(maxima)] == 1
    assert min(minima) == sum(g[0] for g in frac)
    assert max(maxima) == sum(g[0] for g in gaps)
    assert sum(g[0] > 0 for g in frac) == 1 and prod(zeros) == 8
    assert sum(median(v) > 0 for group in groups for v in group[1:]) == 13

    def counts(keep):
        indices = np.array(list(product(*[range(len(groups[i])) for i in keep])))
        sums = sum(ranks[i][indices[:, k]] for k, i in enumerate(keep))
        same = sums == sums[0]
        return [
            int(np.all(same[:, cols], axis=1).sum())
            for cols in [[0], [1], [2], [0, 1], [0, 1, 2]]
        ]

    all_counts = counts(range(6))
    assert all_counts[3] == 18
    grouped = sorted((len(g), mean(g[1:]), g[0], min(g[1:])) for g in frac)
    return {
        "set_summaries": [
            [size, str(case), str(low), str(avg)] for size, avg, case, low in grouped
        ],
        "sizes": sorted(map(len, groups)),
        "median_minima": sorted(zeros),
        "case_rate": str(mean(g[0] for g in frac)),
        "control_rate": str(mean(mean(g[1:]) for g in frac)),
        "all_sets": all_counts,
        "biopsy_sets": counts([0, 1, 2, 4]),
    }


TYPES = ("8", "17", "49", "98")
SITES = ("Skin SCC", "Skin Wart", "Eyebrow Hair")
# Closed vocabulary of the checked Table 4, without any subject identifiers.
GENOTYPES = frozenset(
    [
        "A3",
        "A32",
        "A52",
        "A61",
        "A73",
        "A90",
        "A94",
        "B104",
        "B107",
        "B111",
        "B12",
        "B120",
        "B122",
        "B124",
        "B14",
        "B146",
        "B15",
        "B161",
        "B17",
        "B180",
        "B185",
        "B209",
        "B21",
        "B23",
        "B24",
        "B25",
        "B32",
        "B36",
        "B38",
        "B47",
        "B49",
        "B5",
        "B61",
        "B75",
        "B76",
        "B8",
        "B80",
        "B96",
        "B98",
        "G134",
        "G166",
        "G4",
        "G65",
    ]
)


def panel(x):
    """Unavailable -> None. Negative or out-of-panel only -> tested empty set."""
    if x == "NA":
        return None
    if x == "0":
        return set()
    # One observed list uses a space between two labels instead of a comma.
    tokens = x.replace("B17 B23", "B17,B23").split(",")
    if len(tokens) != len(set(tokens)) or not set(tokens) <= GENOTYPES:
        raise ValueError("Unrecognized or duplicated genotype in Table 4")
    return {t for t in TYPES if "B" + t in tokens}


def headers(cells):
    required = ["HPV Genotype in " + site for site in SITES] + [
        f"T Cell ELISpot SFU/10 6 (HPV {t} E6/E7)" for t in TYPES
    ]
    if (
        len(cells) != 10
        or cells[1] != "Is the Patient Transplant or Nontransplant?"
        or cells[3:] != required
    ):
        raise ValueError("Unexpected ordered specimen or response headers in Table 4")


def site_totals(rows, indices, require_scc=False):
    tested = target = responders = opportunities = matches = 0
    for _, specimens, reactive in rows:
        if require_scc and specimens[0] is None:
            continue
        available = [specimens[i] for i in indices if specimens[i] is not None]
        if not available:
            continue
        dna = set().union(*available)
        tested += 1
        target += bool(dna)
        responders += bool(reactive)
        opportunities += bool(dna and reactive)
        concordant = dna & reactive
        if concordant and concordant != {"17"}:
            raise ValueError("Unexpected matched type in Table 4")
        matches += bool(concordant)
    return [tested, target, responders, opportunities, matches]


def response_counts(table, rows):
    """Check Table 4's per-type counts against Table 2 before any exclusions."""
    if len(table) != 13 or table[0][1:3] != [
        "OTR With SCC (n = 28)",
        "Non-OTR With SCC (n = 10)",
    ]:
        raise ValueError("Unexpected Table 2 group headers")
    expected = [[2, 8, 1, 4], [1, 2, 2, 0]]
    observed = []
    for j, (group, size) in enumerate([("Transplant", 28), ("Nontransplant", 10)], 1):
        reactive = [r for status, _, r in rows if status == group]
        if len(reactive) != size:
            raise ValueError("Unexpected Table 4 group size")
        counts = []
        for k, t in enumerate(TYPES):
            label, low, high = table[1 + 3 * k : 4 + 3 * k]
            if label[0] != f"HPV {t}, n (%)" or low[0] != "0 – 10" or high[0] != ">10":
                raise ValueError("Unexpected type or threshold in Table 2")
            count = sum(t in v for v in reactive)
            if count != int(high[j].split()[0]) or size - count != int(
                low[j].split()[0]
            ):
                raise ValueError("Tables 2 and 4 disagree on response counts")
            counts.append(count)
        observed.append(counts)
    if observed != expected:
        raise ValueError("Unexpected full-cohort response counts")
    return observed


def skin(folder):
    html = BeautifulSoup((folder / "oh.html").read_bytes(), "html.parser")
    tab = [
        t
        for t in html.select("article table")
        if "HPV Genotype in Skin SCC" in t.get_text(" ", strip=True)
    ]
    if len(tab) != 1:
        raise ValueError("Expected one Table 4")
    head, *body = tab[0].select("tr")
    headers([" ".join(v.stripped_strings) for v in head.select("td,th")])
    rows = []
    for tr in body:
        cells = [v.get_text(" ", strip=True) for v in tr.select("td,th")]
        assert len(cells) == 10
        if cells[1] == "Healthy family member":
            continue
        assert cells[1] in ["Transplant", "Nontransplant"]
        values = list(map(float, cells[6:]))
        if not all(isfinite(v) and v >= 0 for v in values):
            raise ValueError("Invalid response score in Table 4")
        reactive = {t for t, v in zip(TYPES, values, strict=True) if v > 10}
        rows.append((cells[1], list(map(panel, cells[3:6])), reactive))
    assert Counter(x[0] for x in rows) == {"Transplant": 28, "Nontransplant": 10}

    matches = [
        t
        for t in html.select("article table")
        if t.get_text(" ", strip=True).startswith("ELISpot Response (SFU/10")
    ]
    if len(matches) != 1:
        raise ValueError("Expected one Table 2")
    table2 = [
        [c.get_text(" ", strip=True) for c in tr.select("td,th")]
        for tr in matches[0].select("tr")
    ]
    full_counts = response_counts(table2, rows)
    sites = {
        name: site_totals(rows, [i])
        for i, name in enumerate(["scc", "wart", "eyebrow"])
    }
    assert [sites[k][-1] for k in ("scc", "wart", "eyebrow")] == [0, 1, 2]
    sites["any_scc_tested"] = site_totals(rows, range(3), require_scc=True)
    sites["any"] = site_totals(rows, range(3))
    assert sites["any_scc_tested"] == [27, 9, 10, 3, 2]
    assert sites["any"] == [30, 10, 13, 4, 3]
    out = {"sites": sites, "full_counts": full_counts}
    for key, indices in [
        ("any", [0, 1, 2]),
        ("scc", [0]),
        ("any_scc_tested", [0, 1, 2]),
    ]:
        blocks = []
        observed = 0
        for group in ["Transplant", "Nontransplant"]:
            breadth = Counter()
            opportunity = Counter()
            columns = Counter()
            for status, specimens, reactive in rows:
                if key == "any_scc_tested" and specimens[0] is None:
                    continue
                tested = [specimens[i] for i in indices if specimens[i] is not None]
                if group != status or not tested:
                    continue
                dna = set().union(*tested)
                breadth[len(reactive)] += 1
                columns.update(reactive)
                if dna and reactive:
                    if dna != {"17"}:
                        raise ValueError(
                            "The one-target opportunity model no longer applies"
                        )
                    opportunity[len(reactive)] += 1
                    observed += int(bool(dna & reactive))
            blocks.append(
                {
                    "breadth": [breadth[i] for i in range(5)],
                    "opportunities": [opportunity[i] for i in range(5)],
                    "totals": [columns[t] for t in TYPES],
                }
            )
        assert observed == sites[key][-1]
        out[key] = {"groups": blocks, "observed": observed}
    return out


def spatial(folder):
    raw = source(
        folder,
        "gim.xlsx",
        "7d36ba5e5ce47563742ef16778a7e8f3b1ff12d8a6a6ca573052b0e3ee5ee9cc",
    )
    wb = load_workbook(BytesIO(raw), read_only=True, data_only=True)
    samples = {r[4]: r[3] for r in list(wb["SegmentProperties"].values)[1:]}
    labels = [
        f"Patient_{k:02d}_{reg}_CD45"
        for k in range(1, 18)
        for reg in ["premalignant", "invasive"]
    ]
    assert len(samples) == 102 and {
        k for k, v in samples.items() if v == "CD45"
    } == set(labels)
    genes = ["CD8A", "CD3D", "GZMB", "PRF1", "ITGAE", "CD69", "IFNG"]

    def read(sheet):
        rows = iter(wb[sheet].values)
        head = next(rows)
        assert set(head[1:]) == set(samples)
        idx = [head.index(s) for s in labels]
        v = {}
        tot = np.zeros(34)
        for n, r in enumerate(rows, 1):
            col = np.array([r[j] for j in idx], float)
            tot += col
            if r[0] in genes:
                assert r[0] not in v
                v[r[0]] = col
        assert set(v) == set(genes) and np.isfinite(tot).all() and np.all(tot > 0)
        if sheet == "Q3 Norm":
            assert n == 16789
        return np.array([v[g] for g in genes]), tot

    q, tot = read("Q3 Norm")
    qc, _ = read("Probe QC")
    wb.close()
    results = {}
    for method, m in [("Q3", q), ("rescaled", q / tot)]:
        rows = []
        for marker, v, u in zip(genes, m, qc):
            change = v[1::2] - v[::2]
            rows.append(
                [
                    marker,
                    int(sum(change > 0)),
                    int(sum(change < 0)),
                    int(sum(change == 0)),
                    int(sum((change < 0) & (u[1::2] == u[::2]))),
                ]
            )
        results[method] = rows
    return results


def rebuild(folder, paper=False):
    data = {"ebv": swiss(folder), "hpv": skin(folder)}
    if not paper:
        data["markers"] = spatial(folder)
    return data
