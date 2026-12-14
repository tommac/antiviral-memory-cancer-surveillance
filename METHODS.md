# Analytical scope and reproducibility

The three cohorts serve different purposes. We calculate no joint cancer risk, therapeutic benefit or general preventive effect. All analyses are exploratory. The offline replay starts at aggregate inputs. The optional source run independently rebuilds those inputs, including clinical rank counts and the tissue direction counts.

## How much matched information remains?

![The number of possible case assignments falls from 2,304 to 18 after preserving two clinical rank totals, then to three after also preserving visit count](figures/case_assignments.svg)

[Visit rates](results/visit_rates.csv) use the fraction of processed responses above zero for each person. Average controls within each matched set, then give each set equal weight. There are 105 measurements in 22 people. Each future case has a uniquely smaller fraction than every control in its set. One case did have a positive observation.

In [the allocation table](results/ebv.csv), the four sets of size four and two sets of size three give 2,304 assignments of one case within each set. The published positive-median criterion has eight tied minimum assignments. The fraction score has one. Every restricted reference set includes the observed assignment. Double the smaller inclusive tail and truncate at one.

For the conditional calculation, rank within each set starting at zero, using midranks for ties. Keep assignments having the observed summed case ranks for each indicated covariate. Equal weights under the null follow from a common log-odds slope per rank across sets. This is a sensitivity model. Follow-up medians and visit frequency may themselves respond to disease. Fewer allocations mean poorer resolution and cannot establish confounding. The biopsy subset corresponds to sets 1, 2, 3 and 5.

The EBV summary stores sizes and median tie counts as independently sorted vectors. Their positions cannot be joined. Rates are exact fractions. The five restricted counts are ordered by HIV RNA, CD4, visits, HIV RNA with CD4, then all three. No participant-level ranks are distributed.

## Which HPV matches were possible?

[HPV results](results/hpv.csv) use a response threshold strictly above ten spots per million cells. Include participants with at least one relevant specimen assessed. A negative specimen remains tested. The any-site analysis covers 30 of 38 people with prior carcinoma. The carcinoma-only analysis includes 27. The Results text reports two matches while Table 4 marks three. All three are outside the carcinoma. Restricting any-site eligibility to people with a carcinoma result gives two. That is a possible explanation only.

The grouped input stores two blocks per endpoint, transplant and nontransplant. Each records counts by number of reactive types (zero through four), opportunities by the same breadth and response totals by HPV types 8, 17, 49 and 98. Among people with both a target and a response, the only possible target is HPV17. The source audit checks that property before using this reduced representation.

For each group, count binary tables conditional on row and column sums. The recursion assigns a subset of type columns of the required size to each labeled row, decreasing remaining column capacities. Count a hit for an eligible row if column 17 is selected. Combine groups by convolution. Uniform weights correspond to additive person and group-specific type effects on log odds under a null without matching preference. These assumptions differ from permuting entire response profiles.

The support of the any-site distribution is two to four. Even the maximum gives an upper tail of 3,048/6,564. All 95 carcinoma-only tables give zero. This measures the ability of this particular comparison to detect type enrichment.

## Paired regions

The [spatial table](results/spatial.csv) compares invasive to premalignant CD45 regions from the same excision in 17 people. Count positive, negative and tied differences in the authors’ Q3 Norm sheet. Exclude ties for two-sided exact binomial sign tests. Apply Holm correction across seven markers separately within each scale. Rescaling divides each Q3 value by its column total over the 16,789 retained rows. Equal Probe QC counts can receive different normalized values. The seven markers were an exploratory selection. The equal-count checks followed inspection. No cell count or antigen specificity can be inferred from these markers alone.

## Synthetic analyses

- [Design](results/design.csv) assumes independent matched pairs, a specified proportion of discordant labels, a conditional odds ratio and independent symmetric label errors. Average conditional two-sided exact binomial test power over the number of observed discordant pairs. Record the first size reaching 80% for each of 60 scenarios. Sample sizes are hypothetical.
- [Reliability](results/reliability.csv) solves two-predictor covariance models. Each predictor combines a shared factor and an independent component with unit variances. The outcome includes the negative shared factor and the imposed matched-response coefficient. Unequal measurement error can induce an apparent slope difference even with no specific effect. The repeat calculation assumes a specified fraction of error persists.

The code does not establish memory, prior immune exposure or the onset time of occult cancer. Interpret the examples as limits on inference.

## Additional checks for the two-cohort manuscript

Each Swiss set of size n has fractions summing to S. If the assigned case fraction is f, that set's mean control fraction minus case fraction equals (S − nf)/(n − 1). Increasing f by a positive amount lowers this difference by n/(n − 1) times that amount. Each observed case is the unique minimum in its set. Consequently the observed allocation minimizes the sum of case fractions and maximizes the equal-set mean gap. This remains true for every retained set of allocations that includes the observed one. The two statistics can order other assignments differently. The source run enumerates both across all 2,304 assignments using exact fractions. The standard-library check verifies the distinct minima from [matched-set summaries](results/ebv_sets.csv) and independently averages case and control fractions.

The [HPV site table](results/hpv_sites.csv) gives counts tested, with any assayed DNA target, responding to any type, having both features and having a same-type match. The any_scc_tested row requires an available carcinoma result for eligibility and considers all available sites. The scc row uses carcinoma alone. The any row includes all participants with at least one tested specimen. The [main enumeration](results/hpv.csv) uses the any and scc rows. The [eligibility analysis](results/hpv_eligibility.csv) uses the same algorithm for any_scc_tested. Rejection limits describe the specified nonrandomized upper-tail test with uniform weights on feasible labeled tables.

## Alternative weighting of any-site matches

The sensitivity calculations in [resolution.py](resolution.py) use the same panel and any-site eligibility as the primary analysis. Source validation checks that the only relevant target among people with any response is HPV17. In one alternative, permute entire response profiles among responders within transplant status. The set of responders remains fixed while individuals can receive profiles of another breadth. Only the transplant stratum has opportunities. Seven of its nine responders recognize HPV17, four have an opportunity. The number of ways for j of those four to recognize HPV17 is choose(4,j) times choose(5,7−j). Profile permutations within each class cancel in the probabilities. See [opportunity.csv](results/opportunity.csv).

If unnormalized positive weights have largest-to-smallest ratio at most G, an event containing k of N states has probability at least k / (k + G(N−k)). This is sharp by weighting all states outside the event G times more. The weight_ratio columns give the smallest G for which that lower bound reaches 0.05. This is a sensitivity bound, not an estimate.

In [match_tilt.csv](results/match_tilt.csv), give a table with j matches weight r^j within the fixed margins, for r positive. Writing a,b,c for table counts at 2,3,4, the resulting masses are proportional to a, br and cr². With 3 observed, the maximum likelihood estimate solves a = cr². The conservative central 95% interval inverts inclusive tails. Lower and upper limits solve P(J≥3) = 0.025 and P(J≤3) = 0.025 respectively. This model describes a statistical preference for a match conditional on the margins. It cannot estimate cancer risk. The constant carcinoma count supplies no information about r.

## Restricting participants while retaining all sites

The 27 participants with a carcinoma result retain identical response margins across two definitions of the tissue endpoint. For the any-site endpoint in that subset, 3 of the 7 transplant responders have a target and 6 respond to HPV17. At least 2 matches are forced. Of 19 transplant tables, 6 yield two matches and 13 yield three. Each combines with five nontransplant tables that contribute no matches. The observed two matches therefore have upper tail 1. Even the maximum of three has upper tail 65/95. Restricting tissue itself to carcinoma forces zero matches for those same 95 response tables. This comparison addresses the effect of the eligibility rule without resolving which rule the original authors applied.
