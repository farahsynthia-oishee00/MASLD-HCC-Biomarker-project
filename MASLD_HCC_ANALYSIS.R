# Project: In Silico Identification of Therapeutic Drug Targets & Survival Biomarkers in MASLD Associated HCC(Hepatocelullar Carcinoma) 
# Dataset: GSE14520 (n = 445 liver biopsies)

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

# 1. Load GSE14520 dataset and extract expression & metadata
gset <- getGEO("GSE14520", GSEMatrix = TRUE, getGPL = TRUE)[[1]]
ex <- assay(gset)
pdata <- as.data.frame(colData(gset))
fdata <- as.data.frame(rowData(gset))

# Define Tumor (n = 225) vs. Adjacent Non-Tumor/Normal (n = 220) groups
is_tumor <- apply(pdata, 1, function(row) {
  any(grepl("Tumor", row, ignore.case = TRUE) & 
        !grepl("Non-Tumor|Non Tumor|Normal", row, ignore.case = TRUE))
})
group <- ifelse(is_tumor, "Tumor", "Normal")

# 2. Differential Gene Expression (DEG) analysis using limma
design <- model.matrix(~0 + factor(group))
colnames(design) <- c("Normal", "Tumor")

fit <- lmFit(ex, design)
cont.matrix <- makeContrasts(Tumor - Normal, levels = design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)
deg <- topTable(fit2, adjust.method = "fdr", number = Inf)

# Map probe IDs to Gene Symbols and filter significant DEGs (FDR < 0.05 & |log2FC| > 1.5)
gene_col <- grep("Gene Symbol|Symbol", colnames(fdata), ignore.case = TRUE, value = TRUE)[1]
deg$Gene <- sapply(strsplit(as.character(fdata[rownames(deg), gene_col]), " /// "), `[`, 1)
deg <- deg[!is.na(deg$Gene) & deg$Gene != "" & deg$Gene != "---", ]
deg$Status <- ifelse(deg$adj.P.Val < 0.05 & deg$logFC > 1.5, "Upregulated",
                     ifelse(deg$adj.P.Val < 0.05 & deg$logFC < -1.5, "Downregulated", "Not Significant"))

# 3. Figure 1: Volcano Plot
top_genes <- head(deg[order(deg$adj.P.Val), ], 12)
p1 <- ggplot(deg, aes(x = logFC, y = -log10(adj.P.Val), color = Status)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Downregulated" = "#2b5c8f", "Not Significant" = "grey75", "Upregulated" = "#d9383a")) +
  geom_text_repel(data = top_genes, aes(label = Gene), size = 3.5, fontface = "bold", color = "black") +
  theme_minimal(base_size = 13) +
  labs(title = "Differential Gene Expression in Hepatocellular Carcinoma (GSE14520)",
       subtitle = paste0("Tumor (n = ", sum(group == "Tumor"), ") vs. Non-Tumor Liver Tissue (n = ", sum(group == "Normal"), ")"),
       x = "Log2 Fold Change (Tumor / Normal)", y = "-Log10 Adjusted P-value (FDR)")
ggsave("Figure1_Volcano_Plot.png", plot = p1, width = 8, height = 6, dpi = 300)

# 4. Figure 2: Clustered Heatmap of Top 30 DEGs
deg_unique <- deg[!duplicated(deg$Gene), ]
top30 <- head(deg_unique[order(deg_unique$adj.P.Val), ], 30)
mat <- ex[rownames(top30), ]
rownames(mat) <- top30$Gene
sample_order <- order(group)
mat_ordered <- mat[, sample_order]

annotation_col <- data.frame(Tissue_Type = factor(group[sample_order]))
rownames(annotation_col) <- colnames(mat_ordered)
ann_colors <- list(Tissue_Type = c(Normal = "#2b5c8f", Tumor = "#d9383a"))

pheatmap(mat_ordered, scale = "row", cluster_cols = FALSE, show_colnames = FALSE,
         annotation_col = annotation_col, annotation_colors = ann_colors,
         color = colorRampPalette(c("#2b5c8f", "white", "#d9383a"))(100),
         fontsize_row = 8, main = "Top 30 Differentially Expressed Genes: HCC Tumor vs. Normal Liver",
         filename = "Figure2_Heatmap.png", width = 9, height = 7)

# 5. Figure 3: Biological Pathway (GO) Enrichment
sig_genes <- unique(deg$Gene[deg$Status != "Not Significant"])
entrez_ids <- bitr(sig_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
ego <- enrichGO(gene = entrez_ids$ENTREZID, OrgDb = org.Hs.eg.db, ont = "BP",
                pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)

p3 <- dotplot(ego, showCategory = 12) +
  ggtitle("Enriched Biological Pathways in MASLD-Associated HCC") +
  theme_minimal(base_size = 12)
ggsave("Figure3_Pathway_Enrichment.png", plot = p3, width = 9, height = 6, dpi = 300)

# 6. Figure 4: Kaplan-Meier Survival Analysis (PTTG1)
supp_path <- file.path(Sys.getenv("USERPROFILE"), "Downloads", "GSE14520_Extra_Supplement.txt.gz")
clin_df <- read.delim(supp_path, header = TRUE, stringsAsFactors = FALSE)

pttg1_probe <- rownames(deg[deg$Gene == "PTTG1", ])[1]
tumor_samples <- colnames(ex)[group == "Tumor"]
pttg1_expr <- as.numeric(ex[pttg1_probe, tumor_samples])
names(pttg1_expr) <- tumor_samples

clin_tumor <- clin_df[clin_df$Affy_GSM %in% tumor_samples, ]
clin_tumor$PTTG1 <- pttg1_expr[clin_tumor$Affy_GSM]
clin_tumor$Time <- as.numeric(clin_tumor$Survival.months)
clin_tumor$Status <- as.numeric(clin_tumor$Survival.status)
clin_tumor <- clin_tumor[!is.na(clin_tumor$Time) & !is.na(clin_tumor$Status) & !is.na(clin_tumor$PTTG1), ]
clin_tumor$Group <- ifelse(clin_tumor$PTTG1 >= median(clin_tumor$PTTG1, na.rm = TRUE), "High PTTG1", "Low PTTG1")

fit_surv <- survfit(Surv(Time, Status) ~ Group, data = clin_tumor)
p4 <- ggsurvplot(fit_surv, data = clin_tumor, pval = TRUE, risk.table = TRUE,
                 palette = c("#d9383a", "#2b5c8f"),
                 title = "Overall Survival in HCC Stratified by PTTG1 Expression",
                 xlab = "Time (Months)", ylab = "Overall Survival Probability",
                 legend.title = "Expression Group", legend.labs = c("High PTTG1", "Low PTTG1"))
png("Figure4_Survival_Curve.png", width = 8, height = 7, units = "in", res = 300)
print(p4)
dev.off()

# 7. Figure 5: Diagnostic ROC Curve (PTTG1 & CYP1A2)
cyp_probe <- rownames(deg[deg$Gene == "CYP1A2", ])[1]
roc_pttg1 <- roc(group, as.numeric(ex[pttg1_probe, ]), levels = c("Normal", "Tumor"), direction = "<")
roc_cyp <- roc(group, as.numeric(ex[cyp_probe, ]), levels = c("Normal", "Tumor"), direction = ">")

png("Figure5_ROC_Curve.png", width = 7, height = 6, units = "in", res = 300)
plot(roc_pttg1, col = "#d9383a", lwd = 3, main = "Diagnostic ROC Curve: HCC Tumor vs. Normal Liver")
plot(roc_cyp, col = "#2b5c8f", lwd = 3, add = TRUE)
legend("bottomright",
       legend = c(paste0("PTTG1 (AUC = ", round(auc(roc_pttg1), 3), ")"),
                  paste0("CYP1A2 (AUC = ", round(auc(roc_cyp), 3), ")")),
       col = c("#d9383a", "#2b5c8f"), lwd = 3, bty = "n")
dev.off()

# 8. Figure 6: Therapeutic & Pharmacogenomic Targets
target_genes <- c("PTTG1", "RRM2", "CCNB1", "KPNA2", "ASPM", "PRC1",
                  "CYP1A2", "LCAT", "ESR1", "CYP3A4", "CYP2B6", "NAT2")
deg_targets <- deg[deg$Gene %in% target_genes, ]
deg_targets <- deg_targets[!duplicated(deg_targets$Gene), ]
deg_targets$Category <- ifelse(deg_targets$logFC > 0,
                               "Oncogenic / Cell Cycle Target (Upregulated)",
                               "Drug-Metabolizing / Lipid Axis (Downregulated)")

p6 <- ggplot(deg_targets, aes(x = reorder(Gene, logFC), y = logFC, color = Category)) +
  geom_segment(aes(x = reorder(Gene, logFC), xend = reorder(Gene, logFC), y = 0, yend = logFC), linewidth = 1.2) +
  geom_point(size = 4.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  coord_flip() +
  scale_color_manual(values = c("Drug-Metabolizing / Lipid Axis (Downregulated)" = "#2b5c8f",
                                "Oncogenic / Cell Cycle Target (Upregulated)" = "#d9383a")) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold")) +
  labs(title = "Key Therapeutic & Pharmacogenomic Targets in HCC (GSE14520)",
       subtitle = "Log2 Fold Change of Druggable Oncogenes vs. Hepatic Drug-Metabolizing Enzymes",
       x = "Biomarker / Drug Target Gene", y = "Log2 Fold Change (Tumor vs. Normal Liver)")
ggsave("Figure6_Therapeutic_Targets.png", plot = p6, width = 8.5, height = 6, dpi = 300)