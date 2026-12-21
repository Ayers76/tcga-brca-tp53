# TP53 Mutation in Breast Cancer: Differential Expression and Survival (TCGA-BRCA)

## Summary
This project compares TP53-mutant and wild-type breast tumors in TCGA-BRCA: gene expression, pathways and survival, before and after accounting for PAM50 subtype. The one survival-associated gene it found was then tested in METABRIC.

- **Subtype accounts for most of the large expression differences.** Significant genes drop from 1,925 to 275 after adjusting for subtype.
- **The TP53 effect differs between subtypes** for 2,902 genes. Higher cell-cycle expression in mutant tumors is clear in LumA, LumB and Normal-like tumors, but not in Basal or Her2.
- **TCGA cannot settle whether TP53 mutation affects survival.** Adjusted HR for OS is 1.44 (95% CI 0.89–2.33); follow-up is short and events are few.
- **The EDA2R survival association did not replicate.** HR per SD is 1.76 in TCGA but 1.06 (0.99–1.15) in METABRIC.

## Question
How does TP53 mutation status relate to gene expression and prognosis in breast cancer,
and how much of that association is explained by molecular subtype?

| Role | Analysis | Scripts |
|---|---|---|
| Primary | Expression differences by TP53 status, before and after adjusting for subtype | 05–07 |
| Secondary | Whether the TP53 effect differs between subtypes | 05, 12, 13 |
| Secondary | TP53 status and survival (OS, PFI) | 08, 09, 11 |
| Exploratory | Survival association of the top 20 differentially expressed genes | 10 |
| External validation | EDA2R, the only gene that passed the exploratory step | 14, 15 |

These roles describe how to read the results.

## Data
- **Expression:** TCGA-BRCA (Cancer Genome Atlas Network, 2012) primary tumors, RNA-seq STAR counts (GDC), downloaded with TCGAbiolinks (Colaprico et al., 2016); protein-coding genes only
- **Mutations:** GDC masked somatic MAF. A patient counts as TP53 `mut` if they have any non-silent TP53 variant, and as `wt` otherwise
- **Subtype:** PAM50 (Parker et al., 2009), as assigned in the TCGA pan-gynecologic and breast cancer study (Berger et al., 2018) and supplied by TCGAbiolinks (`paper_BRCA_Subtype_PAM50`)
- **Clinical:** GDC clinical fields (vital status, follow-up, age, AJCC stage); TCGA-CDR (Liu et al., 2018) for PFI and for stage where GDC has none
- **Endpoints:** Time runs from diagnosis. OS: death from any cause; patients alive are censored at last follow-up. PFI, as defined in TCGA-CDR: first progression, recurrence, metastasis, new primary tumor, or death with tumor; patients without these events, including those who died without tumor, are censored
- **Software:** DESeq2 (Love et al., 2014); fgsea (Korotkevich et al., 2016) with MSigDB Hallmark sets (Liberzon et al., 2015); clusterProfiler (Wu et al., 2021); survival (Therneau)
- **External validation:** METABRIC (Curtis et al., 2012; Pereira et al., 2016; Rueda et al., 2019; Illumina HT-12 v3 microarray, 1,979 patients with expression and OS, 1,143 deaths), from [cBioPortal](https://www.cbioportal.org/study/summary?id=brca_metabric) (Cerami et al., 2012; Gao et al., 2013; de Bruijn et al., 2023)
- **Download dates:** GDC data on 2026-11-16; TCGA-CDR and METABRIC on 2026-12-20

| Set | Patients | TP53 mut / wt | Deaths |
|---|---|---|---|
| Expression + mutation calls | 965 | 331 / 634 | – |
| Differential expression (PAM50 available) | 954 | – | – |
| Survival (OS, time > 0) | 945 | 325 / 620 | 130 |
| Survival (PFI, time > 0) | 952 | 327 / 625 | 122 events |
| Multivariable Cox, OS (age, stage, subtype complete) | 914 | – | 121 |
| Multivariable Cox, PFI (same) | 920 | – | 114 events |

TP53 mutation is concentrated in Basal tumors: 149 of 167 Basal tumors are TP53-mutant, compared with 52 of 486 LumA tumors.

## Pipeline
All scripts except 01 read `scripts/00_config.r`, which sets the debug/full mode, seed, cores, survival endpoint and output paths.

| Stage | Script | Step | Main outputs |
|---|---|---|---|
| **Setup** | `00_config.r` | Shared settings and helpers (`tagged()`, `subsample()`) | – |
| **Data** | `01_setup.r` | Install CRAN/Bioconductor packages; download and prepare RNA-seq | `data/brca_se.rds` |
| | `02_merge.r` | Download MAF, call TP53 status, build patient metadata | `data/meta.rds` |
| **Expression** | `03_build_dds.r` | Protein-coding genes; filter (≥10 counts in ≥50 samples); build DESeqDataSet | `data/dds.rds` |
| | `04_pca.r` | VST + PCA, colored by TP53 and by subtype | `PCA_*.png` |
| | `05_deseq.r` | DESeq2: Model 1 `~ TP53`; Model 2 `~ subtype + TP53`; LRT for `subtype:TP53` | `res1_*.csv`, `res2_*.csv`, `res_interaction_*.csv` |
| | `06_compare.r` | Compare the two models; volcano plot; counts for MDM2 / CDKN1A / MKI67 | `lfc_compare_*.png`, `volcano_*.png` |
| | `07_enrichment.r` | fgsea on Hallmark sets (ranked by Wald stat); GO BP on up/down genes | `gsea_hallmark_*.csv/png`, `go_*.csv/png` |
| **Survival** | `08_survival_data.r` | Build survival table (endpoint, time in years, stage collapsed to I–IV) | `data/surv_<ENDPOINT>.rds` |
| | `09_survival.r` | Kaplan–Meier; univariable, multivariable and subtype-stratified Cox; PH check | `km_tp53_*.png`, `cox_*.csv`, `schoenfeld_*.png` |
| | `10_gene_survival.r` | Cox model per top-20 DE gene (VST z-score), adjusted for TP53, age and stage, stratified by subtype | `gene_cox_*.csv` |
| | `11_time_split.r` | Separate TP53 HRs for early and late follow-up (split at 5 years; 3 years as a check) | `cox_timesplit_*.csv` |
| **Subtype effects** | `12_subtype_effects.r` | DESeq2 TP53 effect within each subtype | `res_by_subtype_*.csv` |
| | `13_subtype_compare.r` | Compare subtype-specific effects: key genes and Hallmark GSEA | `subtype_*.png`, `gsea_by_subtype_*.csv` |
| **External validation** | `14_metabric_data.r` | Download METABRIC expression, TP53 mutations and clinical data from cBioPortal (cached) | `data/metabric.rds` |
| | `15_metabric_validation.r` | Test the EDA2R survival association in METABRIC | `metabric_*.csv`, `metabric_eda2r.png` |

Results go to `results/summaries/` (tables) and `results/figures/` (plots). File names end in `_DEBUG` or `_FULL`, depending on the mode. Survival outputs from 08, 09 and 11 depend only on the endpoint (`_OS` or `_PFI`), not on the mode.

## Key decisions and rationale
1. **Adjusting for subtype.** TP53 mutation is strongly confounded with subtype: most Basal tumors are TP53-mutant and most LumA tumors are wild-type. Model 1 (`~ TP53`) mixes the TP53 effect with the subtype difference. Model 2 (`~ subtype + TP53`) compares mutant and wild-type tumors within subtypes and reports one combined effect. Whether that effect differs between subtypes is tested separately with a likelihood-ratio test on `subtype:TP53`. Putting the interaction in the main model would make the TP53 coefficient refer to the reference subtype only (Basal, with just 18 wild-type tumors).
2. **Patients without mutation calls are excluded, not treated as wild-type.** A patient missing from the MAF has no evidence of being wild-type, so only patients who appear in the MAF are kept.
3. **One sample per patient.** RNA-seq is restricted to primary tumors and deduplicated by patient barcode, so each patient enters the models once.
4. **Effect-size threshold** (|log2FC| > 1) in addition to FDR < 0.05. With ~950 samples, DESeq2 calls very small fold changes significant, and parametric DE tests are known to inflate false positives at large sample sizes (Li et al., 2022).
5. **Two endpoints, OS and PFI.** OS comes from the GDC clinical data. TCGA-CDR recommends PFI for BRCA because follow-up is short and deaths are few, so both are reported. `ENDPOINT` in `00_config.r` selects one.
6. **Stratified Cox as a sensitivity analysis.** A model stratified by subtype lets each subtype have its own baseline hazard. It is reported alongside the adjusted model.
7. **Filling in missing stage.** GDC has no usable stage (I–IV) for 93 of the 945 OS patients, and 40 of them died. TCGA-CDR supplies a stage for 73 of them. Where both sources have a stage, they agree for 845 of 851 patients. GDC values are kept when available.

## Results
All results below are from the full run (`DEBUG <- FALSE`). 17,169 protein-coding genes passed filtering.

### Differential expression
![PCA by subtype](results/figures/PCA_Subtype_FULL.png)

*PCA of variance-stabilized counts (500 most variable genes). PC1 mainly separates Basal from luminal tumors, so subtype is a major source of expression variation. The two axes show 29% of the variance.*

Significant means FDR < 0.05 and |log2FC| > 1.

| Model | Significant genes | Up in mut | Down in mut |
|---|---|---|---|
| Model 1 `~ TP53` | 1,925 | 1,249 | 676 |
| Model 2 `~ subtype + TP53` | 275 | 171 | 104 |
| Overlap | 225 | | |

- Adjusting for subtype removes most of the large differences: significant genes drop from 1,925 to 275. Log2 fold changes of the two models correlate at r = 0.66, and 222 of the 225 shared genes change in the same direction.
- Without the fold-change filter, 13,389 genes (78%) reach FDR < 0.05 in Model 1 and 5,838 (34%) in Model 2, so many small TP53-associated differences remain after adjustment.
- Canonical p53 targets are lower in mutant tumors: MDM2 log2FC −0.68 (FDR 2.4e-21), CDKN1A −0.72 (FDR 5.1e-16). Both miss the |log2FC| > 1 cutoff. The proliferation marker MKI67 is higher: +0.38 (FDR 2.3e-5).
- **The TP53 effect varies by subtype.** The interaction test is significant for 2,902 genes (17%), including 169 of the 275 significant genes, MDM2 and CDKN1A. Model 2 fits one common TP53 effect for all subtypes, which does not hold for these genes, so its estimate is a combined effect and not the effect in any one subtype. For them, including MDM2 and CDKN1A, use the [within-subtype results](#tp53-effect-within-each-subtype). The test shows that effects differ, not in which subtype or by how much. It uses FDR < 0.05 with no fold-change cutoff, so 2,902 should not be compared with 275.

![Model 1 vs Model 2 log2FC](results/figures/lfc_compare_FULL.png)

*Each point is a gene; the dashed line marks equal estimates. Most genes with large Model 1 fold changes move toward zero after adjusting for subtype.*

### Pathways
Hallmark GSEA on Model 2, ranked by the Wald statistic: 23 of 50 sets have FDR < 0.05.

| Direction | Selected Hallmark sets (NES, FDR) |
|---|---|
| Higher in mut | E2F_TARGETS (3.00, 4.7e-26), G2M_CHECKPOINT (2.97, 2.3e-25), MTORC1_SIGNALING (2.60, 4.4e-16), MYC_TARGETS_V1 (2.52, 1.7e-14), ALLOGRAFT_REJECTION (2.26, 2.7e-10) |
| Lower in mut | ESTROGEN_RESPONSE_EARLY (−1.89, 6.7e-6), P53_PATHWAY (−1.69, 3.2e-4) |

- The strongest signal is higher expression of proliferation and cell-cycle genes in TP53-mutant tumors. The p53 pathway is lower, which fits loss of p53 transcriptional activity and agrees with MDM2 and CDKN1A, both direct p53 targets (el-Deiry et al., 1993; Wu et al., 1993). Higher cell-cycle expression in TP53-mutant tumors has been reported before, in breast cancer (Miller et al., 2005) and across TCGA cancer types (Donehower et al., 2019). In Miller et al., many cell-cycle genes were no longer clearly associated with p53 status after adjusting for histologic grade and ER status. Model 2 adjusts for subtype but not for grade, so part of the signal here may reflect grade.
- GO BP: up-regulated genes give 14 terms (e.g. cell fate specification, antibacterial humoral response); down-regulated genes give 33 (e.g. synaptic signaling via neuropeptide, glutamate secretion). All have FDR above 0.01.

![GSEA Hallmark](results/figures/gsea_hallmark_FULL.png)

*The 20 significant Hallmark sets (FDR < 0.05) with the largest absolute NES, Model 2.*

### TP53 effect within each subtype
![Key genes by subtype](results/figures/subtype_genes_FULL.png)

*TP53-mutant vs wild-type log2 fold change within each subtype. The 95% intervals are not adjusted for multiple testing, so an interval that excludes 0 can still have FDR above 0.05.*

| Subtype | mut / wt | MDM2 log2FC | CDKN1A log2FC | E2F_TARGETS NES | P53_PATHWAY NES |
|---|---|---|---|---|---|
| Basal | 149 / 18 | −0.13 | −0.37 | 0.90 | −2.02* |
| Her2 | 52 / 24 | −0.98* | −1.02* | 1.22 | −1.22 |
| LumA | 52 / 434 | −0.46* | −0.38* | 3.16* | −0.96 |
| LumB | 68 / 124 | −1.10* | −1.19* | 2.47* | −1.45* |
| Normal | 10 / 23 | −0.15 | −0.41 | 2.98* | −1.34* |

\* FDR < 0.05, calculated separately within each subtype

- MDM2, CDKN1A, EDA2R and DDB2 are lower in mutant tumors in every subtype. The drop is largest in LumB.
- The proliferation signal in the pooled model comes mainly from LumA, LumB and Normal-like tumors. It is not significant in Basal or Her2.
- MYC_TARGETS_V1 and ALLOGRAFT_REJECTION go in opposite directions: lower in mutant Basal tumors, higher in mutant LumA and LumB tumors.
- Group sizes are uneven. Basal has 18 wild-type tumors and Normal-like has 10 mutant tumors, so a non-significant result there is weak evidence of no effect, and numbers of significant genes should not be compared across subtypes.

![Hallmark GSEA by subtype](results/figures/subtype_gsea_FULL.png)

*Hallmark sets significant in at least three subtypes, plus the p53 pathway.*

### Survival (OS and PFI)
**Follow-up is short:** the median is 2.6 years for OS and 2.5 years for PFI (reverse Kaplan–Meier), with 130 deaths and 122 PFI events. Long-term results are therefore uncertain.

![KM by TP53, OS](results/figures/km_tp53_OS.png)
![KM by TP53, PFI](results/figures/km_tp53_PFI.png)

*Unadjusted Kaplan–Meier curves with log-rank p values. Few patients remain at risk after 10 years (33 for OS, 26 for PFI), so the right side of the curves is unreliable.*

HR for TP53 mut vs wt:

| Model | OS (914 patients, 121 deaths) | p | PFI (920 patients, 114 events) | p |
|---|---|---|---|---|
| Univariable | 1.36 (0.95–1.95) | 0.10 | 1.40 (0.97–2.04) | 0.07 |
| + age, stage, subtype | 1.44 (0.89–2.33) | 0.14 | 1.14 (0.69–1.89) | 0.61 |
| + age, stage, strata(subtype) | 1.47 (0.90–2.38) | 0.12 | 1.21 (0.73–2.02) | 0.46 |

- No model shows a significant association between TP53 mutation and OS or PFI. All estimates are above 1, but the confidence intervals are wide and include both no effect and a moderate increase in risk.
- **Proportional hazards are violated** in the multivariable models (Schoenfeld global p = 0.006 for OS and 0.0002 for PFI; for the TP53 term, p = 0.11 and 0.04). The Kaplan–Meier curves also cross late in follow-up, at about 8–10 years. The HRs should be read as averages over follow-up, not constant effects.

**HR by follow-up period** (adjusted for age and stage, stratified by subtype):

| Endpoint | Period | Events wt / mut | HR (95% CI) | p | Early vs late p |
|---|---|---|---|---|---|
| OS | ≤ 5 years | 42 / 41 | 1.60 (0.91–2.82) | 0.10 | 0.56 |
| OS | > 5 years | 28 / 10 | 1.15 (0.44–3.03) | 0.77 | |
| PFI | ≤ 5 years | 53 / 42 | 1.13 (0.65–1.96) | 0.67 | 0.49 |
| PFI | > 5 years | 13 / 6 | 1.86 (0.52–6.64) | 0.34 | |

- There is no clear evidence that the TP53 effect differs between early and late follow-up. The OS estimate is higher early on, but PFI points the other way, and the late periods have few events. Splitting at 3 years gives no significant result either (OS ≤ 3 years: HR 1.94, 0.98–3.84, p = 0.056).
- After the split, the TP53 terms show no PH violation, but the global test is still significant (p = 0.016 for OS, 0.007 for PFI), so other covariates remain imperfectly modeled.

**Gene-level Cox (top 20 Model 2 genes, adjusted for TP53, age and stage, stratified by subtype).** EDA2R, a p53 target gene (Tanikawa et al., 2009), is the only gene with FDR < 0.05, and it passes for both endpoints: HR per SD 1.76 (95% CI 1.42–2.17, FDR 3.0e-6) for OS and 1.48 (1.18–1.84, FDR 0.011) for PFI. The two endpoints come from the same patients, so this is not independent validation.

### External validation: EDA2R does not replicate in METABRIC
![EDA2R hazard ratios in TCGA and METABRIC](results/figures/metabric_eda2r.png)

*OS hazard ratio per SD of EDA2R expression, with SD calculated within each cohort.*

The model, the success criterion (HR > 1 with p < 0.05) and the sensitivity analyses were fixed before looking at METABRIC survival results.

- **Primary analysis** (same model as TCGA, except that the METABRIC subtypes include a claudin-low class that TCGA does not have; 1,396 patients, 789 deaths): HR per SD 1.06 (95% CI 0.99–1.15, p = 0.11), compared with 1.76 in TCGA. All five sensitivity analyses give HRs of 1.01–1.07, none significant.
- **The platform explains only part of the gap.** METABRIC uses microarrays, and the EDA2R probe signal is weak (log2 SD 0.16), which pulls the HR toward 1. The probe still carries some signal: EDA2R is lower in TP53-mutant tumors after adjusting for subtype, by 0.31 SD compared with 0.64 SD in TCGA. If noise halved the survival effect in the same way, the expected HR would be about 1.3, which is above the METABRIC interval. This is a rough, post hoc calculation.
- The EDA2R association should therefore be treated as unconfirmed. A second RNA-seq cohort would be a better test than another microarray cohort.
- **Not a new finding:** in the same model, TP53 mutation is associated with worse OS in METABRIC (HR 1.37, 95% CI 1.15–1.64, p = 4.9e-4). This agrees with earlier studies: TP53 mutation was associated with higher breast cancer-specific mortality in Olivier et al. (2006), and with worse overall and breast cancer-specific survival in METABRIC itself (Silwal-Pandit et al., 2014). TCGA gives a similar estimate (1.47) with a much wider interval. This comparison was not in the analysis plan, and the TP53 term violates proportional hazards (p = 0.003), so the HR is an average over follow-up.

## Limitations
- Short follow-up (median 2.6 years for OS) and few events give low power for OS and PFI
- Proportional hazards do not fully hold in the Cox models, even after splitting the TP53 effect by period
- Large-sample false positives in DESeq2 (Li et al., 2022)
- Observational data: TP53 status is not randomized, and adjustment covers only measured confounders
- The gene-level Cox analysis (10) tests DE-selected genes, so it is exploratory
- METABRIC has no stage I–IV for 525 of 1,979 patients, mostly in cohorts 3–5; using tumor size and nodes instead gives the same conclusion for EDA2R

## Reproduce
Run everything from the project root (all paths are relative to it).

First download [TCGA-CDR-SupplementalTableS1.xlsx](https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81) from the [GDC PanCanAtlas page](https://gdc.cancer.gov/about-data/publications/pancanatlas) and save it in `data/`.

```r
# Once: install packages, download data, build metadata
Rscript scripts/01_setup.r
Rscript scripts/02_merge.r

# Analysis (03–15; 14 needs internet access the first time)
Rscript run_all.R
```

`run_all.R` runs the scripts in order and stops at the first failure. To resume, run the remaining scripts one by one. The last full run of 03–13 took about 20 minutes with 8 cores on Windows 10; set `N_CORES` in `scripts/00_config.r` to match your machine.

To get PFI results, set `ENDPOINT <- "PFI"` in `scripts/00_config.r` and run 08–11 again.

`DEBUG <- TRUE` in `scripts/00_config.r` makes 04–07, 10, 12 and 13 run on a random 200-sample subset (seed 76), for quick testing. Scripts 03, 08, 09, 11, 14 and 15 always use all patients. Set `DEBUG <- FALSE` for full results.

R and package versions from the last full run are in [`results/sessionInfo.txt`](results/sessionInfo.txt).

Raw downloads (`GDCdata/`, `data/`), `*.rds` files and `res_by_subtype_*.csv` (13 MB, rebuilt by script 12) are git-ignored.

## References
**Data**
- Cancer Genome Atlas Network. Comprehensive molecular portraits of human breast tumours. *Nature* 2012;490:61–70. [doi:10.1038/nature11412](https://doi.org/10.1038/nature11412)
- Liu J, et al. An integrated TCGA pan-cancer clinical data resource to drive high-quality survival outcome analytics. *Cell* 2018;173:400–416.e11. [doi:10.1016/j.cell.2018.02.052](https://doi.org/10.1016/j.cell.2018.02.052)
- Berger AC, et al. A comprehensive pan-cancer molecular study of gynecologic and breast cancers. *Cancer Cell* 2018;33:690–705.e9. [doi:10.1016/j.ccell.2018.03.014](https://doi.org/10.1016/j.ccell.2018.03.014) (source of the PAM50 labels)
- Curtis C, et al. The genomic and transcriptomic architecture of 2,000 breast tumours reveals novel subgroups. *Nature* 2012;486:346–352. [doi:10.1038/nature10983](https://doi.org/10.1038/nature10983) (METABRIC)
- Pereira B, et al. The somatic mutation profiles of 2,433 breast cancers refine their genomic and transcriptomic landscapes. *Nature Communications* 2016;7:11479. [doi:10.1038/ncomms11479](https://doi.org/10.1038/ncomms11479) (METABRIC mutations)
- Rueda OM, et al. Dynamics of breast-cancer relapse reveal late-recurring ER-positive genomic subgroups. *Nature* 2019;567:399–404. [doi:10.1038/s41586-019-1007-8](https://doi.org/10.1038/s41586-019-1007-8) (METABRIC)
- Cerami E, et al. The cBio cancer genomics portal: an open platform for exploring multidimensional cancer genomics data. *Cancer Discovery* 2012;2:401–404. [doi:10.1158/2159-8290.CD-12-0095](https://doi.org/10.1158/2159-8290.CD-12-0095)
- Gao J, et al. Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal. *Science Signaling* 2013;6(269):pl1. [doi:10.1126/scisignal.2004088](https://doi.org/10.1126/scisignal.2004088)
- de Bruijn I, et al. Analysis and visualization of longitudinal genomic and clinical data from the AACR Project GENIE Biopharma Collaborative in cBioPortal. *Cancer Research* 2023;83:3861–3867. [doi:10.1158/0008-5472.CAN-23-0816](https://doi.org/10.1158/0008-5472.CAN-23-0816)
- Parker JS, et al. Supervised risk predictor of breast cancer based on intrinsic subtypes. *Journal of Clinical Oncology* 2009;27:1160–1167. [doi:10.1200/JCO.2008.18.1370](https://doi.org/10.1200/JCO.2008.18.1370) (PAM50)

**Methods and software**
- Colaprico A, et al. TCGAbiolinks: an R/Bioconductor package for integrative analysis of TCGA data. *Nucleic Acids Research* 2016;44:e71. [doi:10.1093/nar/gkv1507](https://doi.org/10.1093/nar/gkv1507)
- Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 2014;15:550. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)
- Li Y, et al. Exaggerated false positives by popular differential expression methods when analyzing human population samples. *Genome Biology* 2022;23:79. [doi:10.1186/s13059-022-02648-4](https://doi.org/10.1186/s13059-022-02648-4) ([author correction, 2026](https://doi.org/10.1186/s13059-026-04348-9); the main conclusions are unchanged)
- Korotkevich G, et al. Fast gene set enrichment analysis. *bioRxiv* 2016. [doi:10.1101/060012](https://doi.org/10.1101/060012) (fgsea)
- Liberzon A, et al. The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Systems* 2015;1:417–425. [doi:10.1016/j.cels.2015.12.004](https://doi.org/10.1016/j.cels.2015.12.004)
- Wu T, et al. clusterProfiler 4.0: a universal enrichment tool for interpreting omics data. *The Innovation* 2021;2:100141. [doi:10.1016/j.xinn.2021.100141](https://doi.org/10.1016/j.xinn.2021.100141)
- Therneau TM. survival: a package for survival analysis in R. R package version 3.8-3. [doi:10.32614/CRAN.package.survival](https://doi.org/10.32614/CRAN.package.survival)

**TP53 biology and prior studies**
- el-Deiry WS, et al. WAF1, a potential mediator of p53 tumor suppression. *Cell* 1993;75:817–825. [doi:10.1016/0092-8674(93)90500-P](https://doi.org/10.1016/0092-8674%2893%2990500-P) (CDKN1A)
- Wu X, et al. The p53-mdm-2 autoregulatory feedback loop. *Genes & Development* 1993;7:1126–1132. [doi:10.1101/gad.7.7a.1126](https://doi.org/10.1101/gad.7.7a.1126)
- Tanikawa C, et al. XEDAR as a putative colorectal tumor suppressor that mediates p53-regulated anoikis pathway. *Oncogene* 2009;28:3081–3092. [doi:10.1038/onc.2009.154](https://doi.org/10.1038/onc.2009.154) (EDA2R)
- Miller LD, et al. An expression signature for p53 status in human breast cancer predicts mutation status, transcriptional effects, and patient survival. *PNAS* 2005;102:13550–13555. [doi:10.1073/pnas.0506230102](https://doi.org/10.1073/pnas.0506230102)
- Olivier M, et al. The clinical value of somatic TP53 gene mutations in 1,794 patients with breast cancer. *Clinical Cancer Research* 2006;12:1157–1167. [doi:10.1158/1078-0432.CCR-05-1029](https://doi.org/10.1158/1078-0432.CCR-05-1029)
- Silwal-Pandit L, et al. TP53 mutation spectrum in breast cancer is subtype specific and has distinct prognostic relevance. *Clinical Cancer Research* 2014;20:3569–3580. [doi:10.1158/1078-0432.CCR-13-2943](https://doi.org/10.1158/1078-0432.CCR-13-2943)
- Donehower LA, et al. Integrated analysis of TP53 gene and pathway alterations in The Cancer Genome Atlas. *Cell Reports* 2019;28:1370–1384.e5. [doi:10.1016/j.celrep.2019.07.001](https://doi.org/10.1016/j.celrep.2019.07.001)
