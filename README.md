# Antiviral memory and cancer surveillance

[![Verify analysis](https://github.com/tommac/antiviral-memory-cancer-surveillance/actions/workflows/verify.yml/badge.svg)](https://github.com/tommac/antiviral-memory-cancer-surveillance/actions/workflows/verify.yml)
[![Software DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25170279.svg)](https://doi.org/10.5281/zenodo.25170279)

How much information do human studies contain about an early antiviral response to cancer? This software measures which comparisons can distinguish specific immune recognition from broader differences in immune health. It preserves three separate clinical contexts.

![Conditional distribution of the number of matching people, from two to four, with three observed](figures/type_matches.svg)

- **Skin papillomavirus.** The published table yields three blood-to-tissue matches across all sites. With response breadth and viral type totals fixed within transplant groups, at least two matches are inevitable. All 95 eligible carcinoma-only tables have zero matches.
- **Epstein–Barr virus.** The six future lymphoma cases had a lower fraction of positive response visits than their matched controls. Preserving both HIV RNA and CD4 rank totals leaves only 18 of 2,304 possible case assignments.
- **Spatial expression.** In paired skin regions from 17 people, no marker passed a Holm-adjusted 5% threshold across seven exploratory comparisons. The regions were sampled at the same time.

These observations cannot establish that pre-existing antiviral memory prevents cancer. No study in this release tracks earlier local, virus-specific memory and later growth of the same abnormal lineage.

## Reproduce the revision

The archived [v1.0.0 source](https://github.com/tommac/antiviral-memory-cancer-surveillance/tree/4513ae101ac6f4ebf2964df9dd8ae3141bac3f17) and [first journal verifier](https://github.com/tommac/antiviral-memory-cancer-surveillance/tree/d342b4e93b640cd47c8d5e613b03adeb6d6b702b) are separate commits. This checkout extends their checks and preserves their original results. The badge and CITATION.cff refer to the archived software.



Use Python 3.12 in the repository root. On Windows use the interpreter in .venv/Scripts.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m unittest discover -v
.venv/bin/python reproduce.py --check
```

The default check uses grouped statistics and synthetic scenarios. It verifies eleven CSV files and two SVG figures in memory. Omit `--check` to write them. No network is needed after installing dependencies.

To verify only the two manuscript cohorts and the synthetic reliability example, run the following with the three files listed under Gasser and Oh in [DATA.md](DATA.md). No spatial workbook is needed. This compares nine CSVs and two figures. The additional [matched-set](results/ebv_sets.csv) and [specimen](results/hpv_sites.csv) tables report the inputs to the manuscript contrasts.

```sh
.venv/bin/python reproduce.py --check --paper --sources /path/to/source-directory
```

For **all studies including the separate spatial analysis**, follow [DATA.md](DATA.md) to obtain the original material independently. The optional check reads it in memory, recomputes the grouped statistics and verifies the outputs. Keep downloads outside your checkout.

```sh
.venv/bin/python reproduce.py --check --sources /path/to/source-directory
```

## Explore

[Methods and limitations](METHODS.md) · [Data terms and sources](DATA.md) · [Matched case assignments](results/ebv.csv) · [HPV matches](results/hpv.csv) · [Paired tissue results](results/spatial.csv) · [Hypothetical study sizes](results/design.csv)

Please cite [the archived v1.0.0 software](https://doi.org/10.5281/zenodo.25170279) and the relevant original studies by [Gasser et al.](https://doi.org/10.1371/journal.pmed.0040096), [Oh et al.](https://doi.org/10.1016/j.xjidi.2026.100526) and [Gim et al.](https://doi.org/10.1111/exd.70125). See [CITATION.cff](CITATION.cff).

The [MIT license](LICENSE) applies to original code. Original analyses and graphics have separate terms. AI tools assisted with literature review, coding, statistical analysis, tests and documentation. This software is exploratory, with no claim of clinical validation or external peer review.

## Offline journal check

Run `python -S -B verify.py` with Python 3.12 and its standard library. This independent check enumerates the HPV tables by columns and checks the EBV tail probabilities and rate difference from grouped inputs. The archived v1.0.0 calculation enumerates the HPV tables by rows. Recovering the EBV rank restrictions and checking the source tables requires the separate source-level run described above.

The [eligibility analysis](results/hpv_eligibility.csv) retains all sites among the 27 people with carcinoma genotyping. Both modes also reconstruct the [profile permutation and weight limits](results/opportunity.csv) and [matching preference interval](results/match_tilt.csv). The latter quantifies uncertainty in blood-to-tissue correspondence under one model. It has no interpretation as cancer risk.
