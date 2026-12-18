# RNA markers of proliferation, mitotic counts and early recurrence in resected stage I lung adenocarcinoma

This repository reproduces the two clinical tables, four supplementary tables, five main figures and four supplementary figures. The surgical analysis compares patients at risk within pathology profiles. Paired models relate RNA to manual counts. TCGA uses automated slide counts. Four microarray series contribute recurrence estimates, while multiregion, spatial, single-cell and proteomic measurements describe the RNA signal.

## Run

Install Arial for the journal figures. The scripts use Liberation Sans when Arial is unavailable. The PDF files retain vector text.

Use Linux, Bash, R 4.4.0 with Bioconductor 3.19 and Python 3.11. The tested direct dependencies are listed in `R-packages.tsv` and `requirements.txt`. Use the exact R package versions for the resampling and enrichment steps. With the curated input folder mounted outside the repository, choose a new output directory.

```sh
bash reproduce.sh /path/to/inputs /path/to/new-output
```

Set `RSCRIPT` or `PYTHON` to select the executable when multiple environments are present. The analysis runs offline. It fixes seeds and the number of parallel workers for each bootstrap, using up to five workers. The program removes temporary model estimates, resamples and per-patient work files at exit. Input files are read only. All checks must pass before the completion message.

The aggregate file `Additional_estimates.tsv` gives the supporting estimates cited in the results and methods. It is for verification and is not an extra manuscript table. The output also contains `Table1.tsv`, `Table2.tsv`, `Supplementary_tables.xlsx` and a `figures` folder of nine PDFs with vector plots and one embedded original histology image in Figure S3. The workbook and plots use the same model fits. The checks in `analysis/check.py` cover patient counts, informative recurrences, paired contrasts and the output inventory.

## Input boundary

The input bundle is maintained separately. The code starts from harmonised clinical records and gene-level assay matrices, before TMM normalisation and RNA scoring. Study-specific eligibility adjudication, source-ID linkage, RNA-seq gene mapping and filtering, cell or spot annotation, and mapping of phosphosites to proteins precede this entry point. ESTIMATE scores and mean spot UCell scores are input covariates. This repository does not download or redistribute biospecimen records, clinical annotations, gene sets or assay matrices. Retain input order to reproduce patient bootstrap draws.

Curated TSV files have headers and use NA for missing values. The 29 curated files and seven unmodified GEO files below belong in one input directory. RDS matrices have features in rows and local sample keys in columns. All keys must agree across files. Dates are represented by elapsed days. The counts below serve as checks for the analysed releases.

| Source | Local input files | Required information |
| --- | --- | --- |
| Boston GSE273377, NYU GSE229705 and TRACERx Zenodo 7683605 and 10932811 with ANORAK annotations | resections.tsv, screening.tsv, BD.rds, BV.rds, NYU.rds, TX.rds, regions.tsv | 454 eligible records with follow-up, 345 with RNA. Include 347 scored tumours before follow-up restrictions. The 156 TRACERx region columns map to 75 patients. The two Boston series share a held-out group. |
| Boston grade audit | boston_grade.tsv | 232 screened tumours before RNA and follow-up selection. Use id, pattern, grade, solid, micropapillary, cribriform and follow_up. The pattern and grade columns come from Predominant_hist and WHO in the Steiner release. |
| Published CCP genes and ORACLE coefficients | panel.tsv | Use score, symbol, weight and gene. The first 31 records give the CCP source symbol, uniform weight 1/31 and mapped symbol. The last 23 give the original ORACLE gene names and coefficients in Supplementary Table 5 order. Use full numerical precision. |
| MSigDB v7.2 | gene_sets.tsv | Two columns named set and gene. Use replication for GO_CELL_CYCLE_DNA_REPLICATION, E2F for HALLMARK_E2F_TARGETS and G2M for HALLMARK_G2M_CHECKPOINT. Preserve the licensed gene lists locally. |
| GEO GPL570 | arrays.tsv, arrays_screening.tsv, probes.tsv, GSE31210.rds, GSE50081.rds, GSE37745.rds, GSE30219.rds | 355 patients. Original intensities, one 54,675-row matrix per series, aligned to the probe, symbol and retained columns of the annotation. For GSE31210 supply all 204 source-eligible tumour columns with distinct IDs. The 162 stage I IDs match arrays.tsv. The other 42 enter only the scale sensitivity analysis. Only GSE31210 is converted to log2(1 + intensity). |
| TCGA-LUAD, GDC clinical records, TCGA-CDR, PACMAN Zenodo 15603656, SMILE and ANORAK | TCGA.rds, slides.tsv | 276 stage I tumours. Use STAR gene counts and the matched subject key. HSC and WSC denote hotspot and whole-slide counts. The exclude_site flag marks the two possible overlapping institutions. DFI is a separate endpoint. |
| GSE273378 | visium_counts.tsv.gz, visium_meta.tsv | Integer gene counts summed over each patient and region class, with ordered profile, patient id, region, library totals, set totals, normalised expression and mean UCell values. Tumour depth checks draw UMIs without replacement. |
| Boston Visium [GSM8427434](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8427434) | Seven files with prefix `GSM8427434_LM_SD_5_` | From GSE273378_RAW.tar extract barcodes.tsv.gz, features.tsv.gz, matrix.mtx.gz, pathology.csv.gz, tissue_positions_list.csv.gz, scalefactors_json.json.gz and tissue_hires_image.png.gz. Preserve the full prefix on each file. |
| KNUCH CELLxGENE collection 0bebef1a-4607-4584-9070-dacf89a0d635 and GSE131907 | KR.tsv, Kim.tsv | Donor code, lineage and counts of cells, all UMIs and replication-gene UMIs for 18 and 9 primary tumour donors. |
| CPTAC LUAD 2020, GDC stage, OmniPath | cptac.tsv, RNA.tsv.gz, protein.tsv.gz, phospho.tsv.gz, site_map.tsv.gz, network.tsv | 110 matched tumours. The first column identifies the measured gene or site. Supply the parent protein map and source, target and mor columns of the kinase network. |

For the surgical analyses the event field encodes censoring (0), recurrence (1), death (2) and second primary (3). The stage field uses IA, IB and I_unspecified. Grade, spread through air spaces, pleural invasion, lymphovascular invasion and growth pattern percentages are the recorded findings. A missing mitotic count is distinct from a count of zero. The code rebuilds the 20% grade indicator and all profile groups. RNA scores are standardised within series before restricting the paired analysis. The TCGA transfer models retain the coefficients estimated in the surgical studies.

## Reading the outputs

- Figure 1A maps the 345 patients to the full analysis and the subset of 222 with manual counts. Figure 1B shows the 35 early recurrences with a comparator in the same series and pathology stratum, with the stratified two-year hazard ratio. Figure 1C uses the unadjusted Aalen–Johansen curves and series-specific RNA medians. Figure 1D shows instantaneous hazard ratios. The full follow-up model in `analysis/audit.R` checks a continuous time interaction against an independent start–stop representation.
- Figure 2 compares DNA replication with manual counts. Two Aalen–Johansen plots compare the higher and lower RNA groups within each count group. Risk tables show the number still at risk, observed events and two-year cumulative incidence with 95% confidence intervals. Median splits use all RNA-eligible patients for RNA and the paired series for count. Recorded-grade estimates are in Table S1. The 330-patient analysis standardises the count on all evaluable patients within series. Paired models use counts in the RNA series.
- Figures 3 and 4 use `analysis/benchmark.R` and `analysis/concordance.R`. Tests use the same 222 patients. Figure 3A compares four clinical models before and after adding RNA. Figure 3B shows the gain in each test study and across studies, with bootstrap intervals. Its right column subtracts the gain without count from the gain with count within each paired draw. All differences use unrounded estimates. Figure 4A shows within-profile hazard ratios before and after adjusting for count. Figure 4B shows changes in concordance with paired bootstrap intervals. It includes the five proliferation measures and ORACLE. Table S3 also includes the two composition measures. The code checks the four principal concordance estimates against the survival package and verifies paired differences and intervals. AUC counts competing events as known non-cases. The Brier calculation uses a training-only intercept.
- Figure 5 uses automated counts from TCGA. Its follow-up panel tracks observed numbers at risk, with recurrence or with follow-up ending before recurrence. It uses time from diagnosis, with observation truncated at 24 months. Figure S1A traces the surgical series. Figures S1B and S1C cover selection and two-year recurrence in the four microarray series, which lack comparable manual counts.
- Figure S2 shows follow-up windows and pathology subgroups. Figure S3 compares regions with the median of all 75 TRACERx patient medians. In its Boston section, UCell scores are recalculated from the original matrix and the 3,229 spots use the GEO coordinates in the original image frame. Source image and data by [Steiner et al.](https://doi.org/10.1038/s41467-026-70600-2), accession GSM8427434. Figure S4 covers Ki-67, CPTAC and single-cell measurements.

## Sensitivity analyses

- Table S1 reports within-profile RNA hazard ratios after excluding each study in turn. The Fine–Gray analysis stratifies by series and adjusts for substage and pathology points. Death and a second primary before recurrence are competing events.
- Table S2 compares RNA associations across the three studies using Cochran’s Q. The ratio divides the count-adjusted RNA HR in TRACERx by that in Boston. The concordance section gives the number of valid bootstrap draws when the four pathology features enter separately.
- Table S4C uses the surgical study coefficients in TCGA. It reports censoring-weighted concordance and a separate analysis excluding sites 97 and J2. The reference model contains substage and automated hotspot count.
- The aggregate file records the transition to the wider manual-count group, the complete Ki-67 subset and TCGA follow-up eligibility. The surgical input contains only patients with evaluable follow-up. Initial screening counts are in `screening.tsv`.

## Published scores

The replication set is GO_CELL_CYCLE_DNA_REPLICATION from MSigDB C5 v7.2. Filtering retains 64 genes in each Boston series and TRACERx (AICDA absent), 65 in NYU and TCGA and 63 on GPL570 (NUGGC and RTEL1 absent).

CCP uses the [published 31 genes](https://doi.org/10.1016/S1470-2045%2810%2970295-3) and the microarray approach of [Wistuba and colleagues](https://doi.org/10.1158/1078-0432.CCR-13-0596), adapted to normalised log RNA sequencing counts. Historical names CDC2, KIAA0101, C18orf24 and ORC6L map to CDK1, PCLAF, SKA1 and ORC6.

ORACLE uses the [2019 coefficients](https://doi.org/10.1038/s41591-019-0595-z) with the variance stabilisation and weighted sum from the [TRACERx code](https://github.com/dhruvabiswas/tracerx-oracle2). The input matrices retain the current study’s expression filters. The analyses use continuous scores standardised within each series. TRACERx contributed to the original research. The CCP and ORACLE calculations are research proxies. The clinical assay thresholds do not apply.

The 20% rule uses the documented high-grade patterns and can omit complex glandular patterns absent from source fields. In Tables S1–S4, points combine the binary indicator and three invasion features. Paired bootstrap intervals use draws with valid estimates for all models in each comparison. The code excludes fits with warnings, non-finite coefficients, absolute coefficients above 15 or no comparable pairs. The analyses that enter the four pathological features separately can have fewer usable draws. No score is chosen on the basis of its performance.
