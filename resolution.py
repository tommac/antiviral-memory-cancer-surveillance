"""Sensitivity of the attainable tail to the type-matching null.

All calculations use the public grouped inputs, with no source rows.
"""

import argparse
import csv
import io
import json
import pathlib
from fractions import Fraction
from math import comb, sqrt

ROOT = pathlib.Path(__file__).resolve().parent


def responders(group):
    n = sum(group["breadth"][1:])
    k = sum(group["opportunities"][1:])
    h = group["totals"][1]
    # Restrict to responders. Every opportunity in the source is HPV17 alone.
    # The h responders carrying column 17 are uniform subsets of the n rows.
    return {
        j: comb(k, j) * comb(n - k, h - j)
        for j in range(max(0, h + k - n), min(k, h) + 1)
    }


def ratio_for_tail(n, top, alpha=Fraction(1, 20)):
    # minimum max/min assignment weight ratio that can bring the tail to alpha
    if not 0 < top < n:
        raise ValueError("Need nonempty tail and complement")
    return max(Fraction(1), Fraction(top, n - top) * (1 - alpha) / alpha)


def limits(counts):
    # At observed 3 of {2,3,4} the weights are a:b*r:c*r*r.
    # The MLE equates endpoint probabilities. Invert inclusive equal tails at 0.025.
    a, b, c = [counts[j] for j in (2, 3, 4)]
    lower = 2 * (a / 39) / (b + sqrt(b * b + 4 * c * a / 39))
    upper = (39 * b + sqrt((39 * b) ** 2 + 4 * c * 39 * a)) / (2 * c)
    return sqrt(a / c), lower, upper


def report(d, hpv_csv):
    a, b = d["hpv"]["any"]["groups"]
    if sum(b["opportunities"]) or d["hpv"]["any"]["observed"] != 3:
        raise ValueError("Unexpected group structure")
    with io.StringIO(hpv_csv) as f:
        fixed = {
            int(x["possible_matches"]): int(x["tables"])
            for x in csv.DictReader(f)
            if x["site"] == "any"
        }
    if set(fixed) != {2, 3, 4}:
        raise ValueError("Unexpected support")
    weights = responders(a)
    if sum(weights.values()) != comb(sum(a["breadth"][1:]), a["totals"][1]):
        raise ValueError("Incomplete assignment set")
    out = io.StringIO()
    table = csv.writer(out, lineterminator="\n")
    table.writerow(
        [
            "scheme",
            "count2",
            "count3",
            "count4",
            "tail3",
            "tail4",
            "weight_ratio3",
            "weight_ratio4",
        ]
    )
    for label, counts in [("fixed_margins", fixed), ("responder_profiles", weights)]:
        low, m, h = [counts[t] for t in (2, 3, 4)]
        n = low + m + h
        table.writerow(
            [
                label,
                low,
                m,
                h,
                str(Fraction(m + h, n)),
                str(Fraction(h, n)),
                str(ratio_for_tail(n, m + h)),
                str(ratio_for_tail(n, h)),
            ]
        )
    estimate, low, high = limits(fixed)
    out2 = (
        "model,conditional_mle,lower_95,upper_95\n"
        + f"tilt_by_match,{estimate:.9f},{low:.9f},{high:.9f}\n"
    )
    return {"opportunity.csv": out.getvalue(), "match_tilt.csv": out2}


def check(write=False):
    d = json.loads((ROOT / "data/summary.json").read_text())
    for file, contents in report(d, (ROOT / "results/hpv.csv").read_text()).items():
        p = ROOT / "results" / file
        if write:
            p.write_text(contents)
        if contents != p.read_text():
            raise ValueError("Mismatch in " + file)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    check(parser.parse_args().write)
    print(
        "Verified profile permutations, tail-weight bounds and the tilted matching model."
    )
