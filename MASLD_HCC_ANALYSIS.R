# MASLD-HCC Gene Expression & Survival Analysis (GSE14520)

library(GEOquery)
library(SummarizedExperiment)
library(limma)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(clusterProfiler)
library(org.Hs.eg.db)
library(survival)
library(survminer)
library(pROC)

# 1. Load GEO dataset and clinical supplement file
if (!exists("gset")) {
  gset <- getGEO("GSE14520", GSEMatrix = TRUE, getGPL = TRUE)[[1]]
}
ex <- assay(gset)
pdata <- as.data.frame(colData(gset))
fdata <- as.data.frame(rowData(gset))

supp_file <- "GSE14520_Extra_Supplement.txt.gz"
if (!exists("clin_df")) {
  if (!file.exists(supp_file)) {
    url <- paste0("https://", "www.ncbi.nlm.nih.gov/geo/download/?acc=GSE14520&format=file&file=GSE14520%5FExtra%5FSupplement%2Etxt%2Egz")
    download.file(url, destfile = supp_file, mode = "wb")
  }
  clin_df <- read.delim(supp_file, header = TRUE, stringsAsFactors = FALSE)
}

# 2. Map probes to gene symbols and average duplicate probes
gene_col <- grep("Gene Symbol|Symbol", colnames(fdata), ignore.case = TRUE, value = TRUE)[1]
symbols <- sapply(strsplit(as.character(fdata[rownames(ex), gene_col]), " /// "), `[`, 1)
keep <- !is.na(symbols) & symbols != "" & symbols != "---"

ex_gene <- avereps(ex[keep, ], ID = symbols[keep])

# 3. Differential expression accounting for patient pairing via duplicateCorrelation
idx <- match(colnames(ex_gene), clin_df$Affy_GSM)
meta <- clin_df[idx, ]

valid <- !is.na(meta$Tissue.Type) & !is.na(meta$LCS.ID) & meta$LCS.ID != ""
ex_paired <- ex_gene[, valid]
meta <- meta[valid, ]

group <- ifelse(grepl("Non-Tumor|Non Tumor|Normal", meta$Tissue.Type, ignore.case = TRUE), "Normal", "Tumor")
group <- factor(group, levels = c("Normal", "Tumor"))
patient <- factor(meta$LCS.ID)

design <- model.matrix(~ 0 + group)
colnames(design) <- c("Normal", "Tumor")
corfit <- duplicateCorrelation(ex_paired, design, block = patient)
fit <- lmFit(ex_paired, design, block = patient, correlation = corfit$consensus)
cont <- makeContrasts(Tumor - Normal, levels = design)
fit2 <- eBayes(contrasts.fit(fit, cont))

deg <- topTable(fit2, adjust.method = "fdr", number = Inf)
deg$Gene <- rownames(deg)
deg$Status <- ifelse(deg$adj.P.Val < 0.05 & deg$logFC > 1.5, "Upregulated",
              ifelse(deg$adj.P.Val < 0.05 & deg$logFC < -1.5, "Downregulated", "Not Significant"))

# Save top 50 genes table
top50 <- head(deg[order(deg$adj.P.Val), c("Gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "Status")], 50)
write.csv(top50, "Top_50_DEGs.csv", row.names = FALSE)

# 4. Figure 1: Volcano plot
top_labels <- head(deg[order(deg$adj.P.Val), ], 12)
p1 <- ggplot(deg, aes(x = logFC, y = -log10(adj.P.Val), color = Status)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Downregulated" = "#2b5c8f", "Not Significant" = "grey75", "Upregulated" = "#d9383a")) +
  geom_text_repel(data = top_labels, aes(label = Gene), size = 3.5, fontface = "bold", color = "black") +
  theme_minimal(base_size = 13) +
  labs(title = "Differential Gene Expression in HCC vs. Paired Normal Liver",
       subtitle = paste0("Tumor (n = ", sum(group == "Tumor"), ") vs. Non-Tumor (n = ", sum(group == "Normal"), ")"),
       x = "Log2 Fold Change (Tumor / Normal)", y = "-Log10 Adjusted P-value (FDR)")
ggsave("Figure1_Volcano_Plot.png", plot = p1, width = 8, height = 6, dpi = 300)

# 5. Figure 2: Heatmap of top 30 genes
top30 <- head(deg[order(deg$adj.P.Val), ], 30)
mat <- ex_paired[top30$Gene, order(group)]
ann_col <- data.frame(Tissue = group[order(group)])
rownames(ann_col) <- colnames(mat)

pheatmap(mat, scale = "row", cluster_cols = FALSE, show_colnames = FALSE,
         annotation_col = ann_col,
         annotation_colors = list(Tissue = c(Normal = "#2b5c8f", Tumor = "#d9383a")),
         color = colorRampPalette(c("#2b5c8f", "white", "#d9383a"))(100),
         fontsize_row = 8, main = "Top 30 Differentially Expressed Genes",
         filename = "Figure2_Heatmap.png", width = 9, height = 7)

# 6. Figure 3: GO biological pathway enrichment
sig_genes <- deg$Gene[deg$Status != "Not Significant"]
sig_ids <- bitr(sig_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
bg_ids <- bitr(deg$Gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

ego <- enrichGO(gene = sig_ids$ENTREZID,
                universe = bg_ids$ENTREZID,
                OrgDb = org.Hs.eg.db, ont = "BP",
                pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)

p3 <- dotplot(ego, showCategory = 12) +
  ggtitle("Enriched Biological Pathways in MASLD-HCC") +
  theme_minimal(base_size = 12)
ggsave("Figure3_Pathway_Enrichment.png", plot = p3, width = 9, height = 6, dpi = 300)

# 7. Figure 4: Kaplan-Meier survival curve for PTTG1 (median cutoff)
tumor_ids <- colnames(ex_paired)[group == "Tumor"]
surv_df <- meta[group == "Tumor", ]
surv_df$PTTG1 <- as.numeric(ex_paired["PTTG1", tumor_ids])
surv_df$Time <- as.numeric(surv_df$Survival.months)
surv_df$Status <- as.numeric(surv_df$Survival.status)
surv_df <- surv_df[!is.na(surv_df$Time) & !is.na(surv_df$Status) & !is.na(surv_df$PTTG1), ]
surv_df$Group <- ifelse(surv_df$PTTG1 >= median(surv_df$PTTG1), "High PTTG1", "Low PTTG1")

fit_km <- survfit(Surv(Time, Status) ~ Group, data = surv_df)
p4 <- ggsurvplot(fit_km, data = surv_df, pval = TRUE, risk.table = TRUE,
                 palette = c("#d9383a", "#2b5c8f"),
                 title = "Overall Survival by PTTG1 Expression (Median Split)",
                 xlab = "Time (Months)", ylab = "Survival Probability",
                 legend.title = "Group", legend.labs = c("High PTTG1", "Low PTTG1"))
png("Figure4_Survival_Curve.png", width = 8, height = 7, units = "in", res = 300)
print(p4)
dev.off()

# 8. Figure 5: ROC curves for PTTG1 and CYP1A2
roc_pttg1 <- roc(group, as.numeric(ex_paired["PTTG1", ]), levels = c("Normal", "Tumor"), direction = "<")
roc_cyp <- roc(group, as.numeric(ex_paired["CYP1A2", ]), levels = c("Normal", "Tumor"), direction = ">")

png("Figure5_ROC_Curve.png", width = 7, height = 6, units = "in", res = 300)
plot(roc_pttg1, col = "#d9383a", lwd = 3, main = "Diagnostic ROC Curve: HCC vs. Normal Liver")
plot(roc_cyp, col = "#2b5c8f", lwd = 3, add = TRUE)
legend("bottomright",
       legend = c(paste0("PTTG1 (AUC = ", round(auc(roc_pttg1), 3), ")"),
                  paste0("CYP1A2 (AUC = ", round(auc(roc_cyp), 3), ")")),
       col = c("#d9383a", "#2b5c8f"), lwd = 3, bty = "n")
dev.off()

# 9. Figure 6: Key drug-metabolizing and oncogenic targets
genes_of_interest <- c("PTTG1", "RRM2", "CCNB1", "KPNA2", "ASPM", "PRC1",
                       "CYP1A2", "LCAT", "ESR1", "CYP3A4", "CYP2B6", "NAT2")
sub_deg <- deg[deg$Gene %in% genes_of_interest, ]
sub_deg$Role <- ifelse(sub_deg$logFC > 0, "Upregulated (Cell Cycle)", "Downregulated (Drug Metabolism / Lipid)")

p6 <- ggplot(sub_deg, aes(x = reorder(Gene, logFC), y = logFC, color = Role)) +
  geom_segment(aes(x = reorder(Gene, logFC), xend = reorder(Gene, logFC), y = 0, yend = logFC), linewidth = 1.2) +
  geom_point(size = 4.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  coord_flip() +
  scale_color_manual(values = c("Downregulated (Drug Metabolism / Lipid)" = "#2b5c8f",
                                "Upregulated (Cell Cycle)" = "#d9383a")) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold")) +
  labs(title = "Dysregulated Oncogenes & Drug-Metabolizing Enzymes in HCC",
       x = "Gene", y = "Log2 Fold Change (Tumor vs. Paired Normal)")
ggsave("Figure6_Therapeutic_Targets.png", plot = p6, width = 8.5, height = 6, dpi = 300)
