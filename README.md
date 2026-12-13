# In Silico Identification of Therapeutic Drug Targets and Survival Biomarkers in MASLD-Associated Hepatocellular Carcinoma (HCC)

## 1. Background & Clinical Rationale
Metabolic dysfunction-associated steatotic liver disease (MASLD) is becoming one of the leading causes of hepatocellular carcinoma (HCC) worldwide. As we know progressive MASLD leads to disruption of hepatic lipid homeostasis and Phase I/II drug-metabolizing enzyme systems harming systemic pharmacotherapy and drug safety. So, it inspired me as a physician. I tried to analyze liver biopsy transcriptomic data to understand how gene expression changes and cause hepatocytes progression from a non tumor cell to HCC state.

I used transcriptomic and longitudinal clinical survival data from **445 human liver biopsies** (**NCBI GEO Accession: `GSE14520`**; 225 non-treated HCC samples vs. 220 paired adjacent non-tumor liver tissues), this study aims to investigate dysregulated metabolic pathways, diagnostic accuracy, survival rates and pharmacogenomic targets relevant to precision medicine and pharmacoepidemiology.

---

## 2. Study Design & Methods
* **Cohort & Platform:** `GSE14520` (Affymetrix Human Genome U133A 2.0 Array; n = 445).
* **Differential Gene Expression ("limma"):** Used linear modeling to compare `Tumor` (n = 225) versus `Non-Tumor` (n = 220) tissues. Differentially expressed genes (DEGs) were filtered using **Benjamini-Hochberg Adjusted P-value (FDR) < 0.05** and **|Log2 Fold Change| > 1.5**.
* **Functional Enrichment ("clusterProfiler"):** conducted Gene Ontology (GO) Biological Process enrichment analysis to see how dysregulated genes affect the physiological liver functions.
* **Prognostic & Diagnostic Modeling ("survival,survminer,pROC"):** performed Kaplan-Meier overall survival analysis with log rank testing and generated ROC to check the diagnostic accuracy to key candidate genes.

---

## 3. Results & Clinical Interpretation
### 1. Global Gene Expression Changes (Volcano Plot)
![Volcano Plot](Figure1_Volcano_Plot.png)
* **What We See:** Out of >20,000 genes across 445 liver biopsies (225 HCC vs. 220 non-tumor), **`PTTG1`** is strongly upregulated which indicates active tumor proliferation. On the other hand, **`ECM1`**, **`VIPR1`**, **`CYP1A2`**, **`LCAT`**, and **`ESR1`** are significantly downregulated (FDR < 0.05, |Log2FC| > 1.5).
* **Clinical Interpretation:** Loss of **`ECM1`** and **`VIPR1`** disrupts normal hepatocytes membrane and cell structure and causes chronic liver disease & later more prone to fibrosis like features. Simultaneously, downregulation of **`CYP1A2`** and **`LCAT`** impair hepatic enzyme induction/inhibition activity that may hamper pharmacokinetcs pathways and may reduce detoxification ability causing toxin accumulation, and limiting drug efficacy, all of which lead to worse HCC prognosis.
*
### 2. Top 30 Biomarker Signature (Heatmap)
![Heatmap](Figure2_Heatmap.png)
* **What We See:** Row-scaled Z-score clustering of the top 30 genes clearly separates healthy liver tissues (left, blue) from HCC tumors (right, red). Overactive cell-cycle genes (**PTTG1**, **RRM2**, **CCNB1**, **KPNA2**) cluster at the top, while suppressed metabolic and detoxification enzymes (**CYP1A2**, **CYP3A4**, **LCAT**, **NAT2**) cluster at the bottom.
* **Clinical Interpretation:** This clear contrast confirms that rapid tumor proliferation alongside the loss of normal liver detoxification and lipid metabolism. The slight color overlap inside the tumor group reflects real world **tumor heterogeneity** across early and advanced cancer stages.
* 
* ### 3. Breakdown of Lipid Metabolism, Detoxification & Synthetic Function (GO Enrichment)
![Pathway Enrichment](Figure3_Pathway_Enrichment.png)
* **What We See:** Dysregulated genes are heavily enriched in **`small molecule catabolic process`**, **`response to xenobiotic stimulus`**, **`carboxylic acid biosynthetic process`**, and **`fatty acid metabolic process`** (adjusted p < 10^-20).
* **Clinical Interpretation:** Disrupted fatty acid metabolism connects MASLD lipid overload directly to HCC progression. At the same time, impaired xenobiotic and small molecule catabolism weakens hepatic detoxification and excretion causing environmental toxins and drug metabolites to accumulate. Furthermore, disruption of **`carboxylic acid biosynthetic process`** reflects impaired hepatic synthetic function affecting clotting factor synthesis and vascular homeostasis which puts patients to higher risk of coagulopathy and **portal hypertension** complications.
* 
* ### 4. Patient Survival Analysis (`PTTG1`)
![Survival Curve](Figure4_Survival_Curve.png)
* **What We See:** Among HCC patients with complete follow-up data (n = 221), splitting the cohort at the intra tumor median (~8.4) showed lower 60 month overall survival in the **High `PTTG1`** group (n = 112, ~50% survival) compared to the **Low `PTTG1`** group (n = 109, ~62% survival), showing an adverse prognostic trend (**log-rank p = 0.12**).
* ![Optimal Survival Curve](Figure7_Optimal_Survival.png)
* **Clinical & Methodological Limitation:** Because normal liver tissue has a baseline **`PTTG1`** expression around **~4.0**, cutting strictly at the intra tumor median **(~8.4)** places patients with moderately elevated levels **(~6.5–8.0)** into the "Low" group. This blurs the survival difference and keeps the p value above 0.05; applying an ROC guided optimal cutoff **(~6.5–7.0)** in a larger cohort would give a more clinically meaningful separation.Later, we found a statistically significant optimal cut-off at *8.37* (*log-rank p = 0.0057), which is very close to the median value (8.4). However, since normal liver tissue has a baseline PTTG1 expression around *~4.0*, setting the cut-off at ~8.37–8.4 is still too high and misses many moderately high-risk patients. Clinically, a lower cut-off around *~7.0–7.5** would be much better for real-world prognosis, even though it did not reach statistical significance in this smaller cohort.

* ### 5. Diagnostic Accuracy (ROC Curve)
![ROC Curve](Figure5_ROC_Curve.png)
* **What We See:** Across all 445 liver biopsies, **`PTTG1` (AUC = 0.981)** and **`CYP1A2` (AUC = 0.970)** separated HCC tumors from non-tumor liver tissues with >97% diagnostic accuracy, maintaining >90% sensitivity at >95% specificity.
* **Clinical Interpretation:** The sharp vertical rise of both curves shows that high specificity is preserved without misclassifying healthy hepatocytes. Using both genes together as a dual-biomarker panel could help screen early malignant transformation in high-risk MASLD patients before advanced symptoms appear or premalignancy stages.
*
### 6. Therapeutic Targets & Drug Metabolism Profile
![Therapeutic Targets](Figure6_Therapeutic_Targets.png)
* **What We See:** Cell-cycle oncogenes **(`PTTG1`, `RRM2`, `CCNB1`, `KPNA2`)** are upregulated 4 to 8 fold (+2 to +3 Log2FC) making them potential targets for inhibitor drugs. Meanwhile, major liver drug-metabolizing enzymes (**`CYP3A4`**, **`CYP1A2`**, **`CYP2B6`**, **`NAT2`**) are downregulated by 8  to 16 fold (-3 to -4 Log2FC).
* **Clinical & Pharmacological Interpretation:** Since **`CYP3A4` and `CYP1A2`** metabolize most clinically prescribed medications and systemic cancer therapies, their sharp drop in HCC means hepatic drug clearance is severely impaired. Giving standard drug doses to these patients carries a high risk of **drug accumulation, hepatotoxicity, and adverse drug reactions (ADRs)**, highlighting the need for careful dose adjustments. Though the samples of biopsy were collected before administration of anti cancer drugs, patients might have taken any self/prescribed administration of any hepatotoxic drugs before.

---

## 4. Study Limitations & Next Steps
1. **Unmeasured Prior Exposures & Genetic Predisposition:** Because **`GSE14520`** tumor biopsies were collected prior to systemic HCC therapy, anti cancer drug effects do not apply here. However, the dataset lacks records on whether patients previously took **hepatotoxic drugs**, received chronic medications for **comorbidities** (whose side effects could impair hepatic enzymes), or carried baseline **genetic predispositions**—all of which act as unmeasured confounders.
2. **Median Cut-Off Dilution in Survival:** As noted in Section 3.4, splitting tumor patients at the intra tumor median (~8.4) masks intermediate-risk patients (~6.5–8.0); future studies should apply optimal cut-point modeling (`surv_cutpoint`).
3. **Real-World Pharmacoepidemiological Validation:** Further work should validate these transcriptomic signatures with external RNA seq cohorts (eg.**TCGA-LIHC**) and link them with longitudinal electronic health records (EHR) or national claims data (such as **Korea NHIS**) using propensity-score matching is needed to evaluate real-world drug-gene interactions and ADR risks in MASLD-HCC patients.

---

## 5. Files in This Repository
## 5. Files in This Repository
* `MASLD_HCC_ANALYSIS.R`: The complete R script used for data extraction, differential gene expression (`limma`), pathway enrichment, survival modeling, ROC curves, and plotting.
* `Figure1_Volcano_Plot.png` to `Figure7_Optimal_Survival.png`: High-resolution (300 DPI) figures showing the differential expression, pathway analysis, survival outcomes, diagnostic accuracy, and therapeutic targets.
*** `Top_50_DEGs.csv`:** A summary table listing the top 50 differentially expressed genes along with their Log2 fold changes and FDR-adjusted p-values.**
*
