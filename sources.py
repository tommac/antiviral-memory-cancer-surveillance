"""Verify licensed local copies and derive grouped statistics in memory."""

import re
from collections import Counter
from fractions import Fraction
from io import BytesIO
from itertools import product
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

    def split(block):
        cells = block.split(b"\x07")[7:]
        return [[int(x) for x in cells[i::7] if x.strip().isdigit()] for i in range(6)]

    a, b = s[s.index(b"case 1") : s.index(b"\rTable\xa0S2")].split(b"ctrls for c1")
    cases, controls = split(a), split(b"ctrls for c1" + b)
    groups = []
    ranks = []
    pos = 1
    for i, (case, ctrl) in enumerate(zip(cases, controls)):
        assert len(case) == n.pop(0)
        g = [case]
        for k in range(3 if i < 4 else 2):
            m = n.pop(0)
            assert len(ctrl) >= m
            g.append(ctrl[:m])
            ctrl = ctrl[m:]
        assert not ctrl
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
    assert not n
    frac = [[Fraction(sum(x > 0 for x in v), len(v)) for v in g] for g in groups]
    assert all(g[0] < min(g[1:]) for g in frac)
    assert all(median(g[0]) == 0 for g in groups)
    # Only the numbers of tied minimum scores enter the unconditioned tests.
    zeros = [sum(median(x) == 0 for x in g) for g in groups]

    def counts(keep):
        indices = np.array(list(product(*[range(len(groups[i])) for i in keep])))
        sums = sum(ranks[i][indices[:, k]] for k, i in enumerate(keep))
        same = sums == sums[0]
        return [
            int(np.all(same[:, cols], axis=1).sum())
            for cols in [[0], [1], [2], [0, 1], [0, 1, 2]]
        ]

    return {
        "sizes": sorted(map(len, groups)),
        "median_minima": sorted(zeros),
        "case_rate": str(mean(g[0] for g in frac)),
        "control_rate": str(mean(mean(g[1:]) for g in frac)),
        "all_sets": counts(range(6)),
        "biopsy_sets": counts([0, 1, 2, 4]),
    }


def skin(folder):
    # The PMC navigation changes. Validate the structured values and panel headers.
    html = BeautifulSoup((folder / "oh.html").read_bytes(), "html.parser")
    tab = [
        t
        for t in html.select("article table")
        if "HPV Genotype in Skin SCC" in t.get_text(" ", strip=True)
    ]
    assert len(tab) == 1
    rows = []
    targets = ["8", "17", "49", "98"]
    for tr in tab[0].select("tr")[1:]:
        cells = [v.get_text(" ", strip=True) for v in tr.select("td,th")]
        assert len(cells) == 10
        if cells[1] == "Healthy family member":
            continue
        assert cells[1] in ["Transplant", "Nontransplant"]

        def panel(x):
            if x == "NA":
                return None
            return set(re.findall(r"\bB(8|17|49|98)\b", x))

        rows.append(
            (cells[1], list(map(panel, cells[3:6])), [float(v) for v in cells[6:]])
        )
    assert len(rows) == 38
    out = {}
    for key, indices in [("any", [0, 1, 2]), ("scc", [0])]:
        blocks = []
        observed = 0
        for group in ["Transplant", "Nontransplant"]:
            breadth = Counter()
            opportunity = Counter()
            columns = Counter()
            for status, specimens, values in rows:
                tested = [specimens[i] for i in indices if specimens[i] is not None]
                if group != status or not tested:
                    continue
                dna = set().union(*tested)
                reactive = {i for i, v in zip(targets, values) if v > 10}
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
                    "totals": [columns[t] for t in targets],
                }
            )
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


def rebuild(folder):
    return {"ebv": swiss(folder), "hpv": skin(folder), "markers": spatial(folder)}
