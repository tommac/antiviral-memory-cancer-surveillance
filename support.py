"""Small deterministic helpers for source audits and repeatable output."""

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def source(folder, filename, sha256):
    raw = (folder / filename).read_bytes()
    if hashlib.sha256(raw).hexdigest() != sha256:
        raise ValueError(
            f"Unexpected source version for {filename}. Review the source before using it."
        )
    return raw


def table(fields, rows):
    f = io.StringIO()
    w = csv.writer(f, lineterminator="\n")
    w.writerow(fields.split())
    for row in rows:

        def format_number(x):
            if isinstance(x, str):
                return x
            if not math.isfinite(x):
                raise ValueError("nonfinite result")
            return (
                f"{float(x):.8f}".rstrip("0").rstrip(".")
                if abs(x) > 0.000000005
                else "0"
            )

        w.writerow([format_number(x) for x in row])
    return f.getvalue()


def main(rebuild, analyze):
    p = argparse.ArgumentParser(
        description="Regenerate the aggregate analysis or check it in memory."
    )
    p.add_argument(
        "--check",
        action="store_true",
        help="Compare generated outputs without rewriting any files",
    )
    p.add_argument(
        "--sources",
        type=Path,
        help="Verify the released statistics against original local source files",
    )
    p.add_argument(
        "--paper",
        action="store_true",
        help="Only the Gasser and Oh cohorts plus the reliability example. Omit the spatial and planning analyses.",
    )
    opts = p.parse_args()
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    data = json.loads((ROOT / "data" / "summary.json").read_text(encoding="utf-8"))
    if opts.paper:
        data.pop("markers")
    if opts.sources:
        fresh = rebuild(opts.sources.resolve(), paper=opts.paper)
        if data != fresh:
            raise ValueError(
                "Source-derived statistics differ from those in this version"
            )
        print("Source-level reconstruction matched.")
        data = fresh
    files = analyze(data)
    from resolution import report

    for name, content in report(data, files["results/hpv.csv"]).items():
        files["results/" + name] = content
    if opts.check:
        print(files["results/opportunity.csv"].strip())
        print(files["results/match_tilt.csv"].strip())
    if opts.check:
        print(
            "EBV sets (size, case, control min, control mean):",
            data["ebv"]["set_summaries"],
        )
        print(
            "EBV cases with positive visits:",
            sum(r[1] != "0" for r in data["ebv"]["set_summaries"]),
            "Median minima product:",
            math.prod(data["ebv"]["median_minima"]),
            "Joint assignments:",
            data["ebv"]["all_sets"][3],
        )
        print(files["results/visit_rates.csv"].strip())
        print(files["results/hpv_sites.csv"].strip())
        print(files["results/hpv.csv"].strip())
        print("HPV Table 2 >10 counts from full Table 4:", data["hpv"]["full_counts"])
        print(files["results/hpv_eligibility.csv"].strip())
    for path, s in files.items():
        dst = ROOT / path
        if opts.check:
            if dst.read_bytes() != s.encode("utf-8"):
                raise ValueError(f"Output differs: {path}")
        else:
            dst.parent.mkdir(exist_ok=True)
            dst.write_bytes(s.encode("utf-8"))
    print("Verified" if opts.check else "Generated", len(files), "aggregate artifacts")
