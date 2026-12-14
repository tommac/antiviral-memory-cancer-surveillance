# Human data and reuse

## Release boundary

The [grouped input](data/summary.json) contains computed summaries of published evidence. It excludes individual response profiles, per-person immune ranks, original participant codes, sample identifiers, images, expression matrices and full source tables. The two planning outputs use mathematical scenarios. No private clinical records were accessed for these analyses.

Original code is under the [MIT license](LICENSE). Original documentation, vector figures and newly computed summaries are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) to the extent the creator holds rights. © 2026 Tom Maciejewski. No rights are asserted over underlying facts, and no third-party material is relicensed. Article and data-provider terms continue to apply. Please cite the investigators. No endorsement is implied.

## Optional verification with local sources

Obtain authorized copies from the source providers. Keep them in a directory outside this repository and use the filenames below. The program opens the files in memory and writes only the public aggregate outputs when run without `--check`. It performs no network requests. Do not add local copies, individual observations or linkage information to an issue, commit, log or release.

### Swiss HIV Cohort

O. Gasser, F. K. Bihl, M. Wolbers and colleagues, [HIV patients developing primary CNS lymphoma lack EBV-specific CD4+ T cell function irrespective of absolute CD4+ T cell counts](https://doi.org/10.1371/journal.pmed.0040096), PLOS Medicine (2007). © 2007 Gasser et al. The article states Creative Commons Attribution. See the [publisher notice](https://journals.plos.org/plosmedicine/article?id=10.1371/journal.pmed.0040096) for its terms.

- Save the [article XML](https://journals.plos.org/plosmedicine/article/file?id=10.1371/journal.pmed.0040096&type=manuscript) as `gasser.xml`.
- Save [supplementary Table S2](https://journals.plos.org/plosmedicine/article/file?type=supplementary&id=10.1371/journal.pmed.0040096.st002) unchanged as `gasser.s2`. The parser reads the reviewed binary layout without executing the document.

We calculated within-set means, counts of ties and numbers of admissible allocations using [Table 1](https://doi.org/10.1371/journal.pmed.0040096.t001) and S2. The published order and counts of visits separate stacked control observations. No calendar dates or individual time courses were inferred.

### Cutaneous HPV type matching

C. C. Oh, C. Tham, N. Z. Hamis and colleagues, [Human papillomavirus E6/7 specific T-cell responses among Asian individuals with cutaneous squamous cell carcinoma](https://doi.org/10.1016/j.xjidi.2026.100526), JID Innovations (2026). The article states [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/).

Save the unmodified [PMC article HTML](https://pmc.ncbi.nlm.nih.gov/articles/PMC13694874/) as `oh.html`. Use the response body containing Table 4, without a browser’s rewritten links or extra markup. Dynamic page headers vary. The program verifies table structure, eligible group counts, target types and all derived grouped statistics. No published rows are distributed.

### Paired skin regions

J.-A. Gim, C. Kim, H. J. Oh and colleagues, [Spatial Transcriptomics Shows a Distinctive Tumour Microenvironment in the Invasive Versus Premalignant Portion of Early Cutaneous Squamous Cell Carcinoma](https://doi.org/10.1111/exd.70125), Experimental Dermatology (2025). The [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12134192/) states [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). That notice does not establish the licensing of the GEO workbook.

Save the [GSE278935 workbook](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278935/suppl/GSE278935_AK_WTA.xlsx) as `gim.xlsx`. Consult [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278935) and [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) for terms and submitter rights. We release only group-level sign counts and results. The workbook stays with the provider.

[sources.py](sources.py) contains the reviewed SHA-256 digests for the Swiss files and GEO workbook. Checksum mismatches stop the run. If the provider revises material, review that version before updating a digest or parser.

## Scope of the revision checks

The two-cohort option uses Gasser Table 1, supplementary Table S2 and Oh Tables 2 and 4. The [EBV table](results/ebv_sets.csv) gives six set summaries sorted by size and then mean control fraction. It retains the case fraction in each summary and the minimum and mean control fractions. Sets of size three have only two controls, so those two moments also determine the other control fraction. These are summaries of published measurements under the Gasser attribution terms. They carry no original subject or set labels. No linkage to individuals should be attempted. The matched-set ordering and ties used for clinical ranks stay in memory.

Table S2 stores one case column per set and stacks the controls separately. In the checked binary document the case block spans ten positions per column. Controls occupy three vertical bands of 11, 4 and 4 positions. The reader preserves these boundaries before dropping blank cells and checks each resulting count against the Table 1 visit count in published order. Equal counts cannot settle identity within a set. This interpretation uses published ordering and makes no inference about calendar dates.

For Oh Table 4 the reader verifies specimen columns in the order carcinoma, wart, eyebrow hair, followed by response columns 8, 17, 49 and 98. It distinguishes unavailable (NA) from tested negative (0). It checks genotype labels against the observed vocabulary before filtering for the four targets. One list separates B17 and B23 with whitespace. The reader accepts this specific pair and rejects unknown labels, extra delimiters and duplicate labels. A genotype outside the panel is tested but contributes no target. The [specimen totals](results/hpv_sites.csv) count each person once per analysis, even if two specimens match. Original table rows are excluded.

Before restricting by specimen availability, the source audit compares Table 4 responses strictly above ten with both response categories in Table 2. Among all 28 transplant participants the positive totals are 2, 8, 1 and 4 for types 8, 17, 49 and 98. Among all ten other participants with carcinoma the totals are 1, 2, 2 and 0. These full-cohort checks precede the separate calculation of response margins within each genotyping denominator. The [eligibility analysis](results/hpv_eligibility.csv) excludes people lacking carcinoma genotyping but retains all available sites for those included.
