setwd("C:/Users/wajiz.pk/Desktop/working directory/rstudio working")
getwd()
list.files()

unzip("cancer.zip", exdir = "C:/Users/wajiz.pk/Desktop/working directory/rstudio working")
list.files()
data <- read.delim("processed.txt", header = TRUE)

head(data)
colnames(data)

# You already loaded processed.txt into `data`. Confirm:
dim(data)        # number of rows (features) and columns (samples / metadata)
colnames(data)   # show column names
head(data, 6)    # first 6 rows
str(data)        # structure of the data frame

# If the first column is probe IDs (non-numeric), use it as rownames:
first_col_is_id <- !all(suppressWarnings(!is.na(as.numeric(as.character(data[[1]])))))

if (first_col_is_id) {
  expr_df <- data
  rownames(expr_df) <- expr_df[[1]]    # set first column as rownames
  expr_df <- expr_df[ , -1, drop = FALSE]  # remove first column
} else {
  expr_df <- data
}

# Convert everything to numeric matrix (samples should be columns)
expr_mat <- as.matrix(expr_df)
mode(expr_mat) <- "numeric"   # coerce to numeric (may produce NAs if non-numeric columns present)

# Remove any all-NA rows (if coercion created non-numeric rows)
expr_mat <- expr_mat[rowSums(is.na(expr_mat)) < ncol(expr_mat), , drop = FALSE]

dim(expr_mat)
colnames(expr_mat)[1:10]

# Install BiocManager if needed
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

# Install core packages (non-interactive)
BiocManager::install(c("limma","AnnotationDbi"), ask = FALSE, update = FALSE)
BiocManager::install(c("org.Hs.eg.db","hgu133plus2.db"), ask = FALSE, update = FALSE)

# CRAN packages
install.packages(c("dplyr","tibble","ggplot2","pheatmap","readr"), dependencies = TRUE)

# Load libraries
library(limma)
library(AnnotationDbi)
library(hgu133plus2.db)   # may be optional if platform differs
library(dplyr)
library(tibble)
library(ggplot2)
library(pheatmap)

# Try mapping; if your platform isn't hgu133plus2, this will give NA and code will continue.
probe_ids <- rownames(expr_mat)
gene_symbols <- tryCatch(
  mapIds(hgu133plus2.db, keys = probe_ids, column = "SYMBOL", keytype = "PROBEID", multiVals = "first"),
  error = function(e) rep(NA, length(probe_ids))
)

# If mapping worked for many probes, keep only mapped probes and set rownames to SYMBOL
if (sum(!is.na(gene_symbols)) > 0) {
  keep <- !is.na(gene_symbols)
  expr_mat_mapped <- expr_mat[keep, , drop = FALSE]
  rownames(expr_mat_mapped) <- gene_symbols[keep]
  # collapse duplicate gene symbols by averaging probes
  expr_final <- limma::avereps(expr_mat_mapped, ID = rownames(expr_mat_mapped))
  message("Probe->gene mapping done; duplicates collapsed by averaging.")
} else {
  expr_final <- expr_mat
  message("Mapping not available or produced no symbols; continuing with original row IDs.")
}

dim(expr_final)

ncol(expr_final)

# Auto-detect keywords in sample names
sample_names <- colnames(expr_final)
lower <- tolower(sample_names)
is_normal <- grepl("normal|control|adjacent|healthy", lower)
is_cancer <- grepl("tumor|tumour|cancer|carcinoma|adenocarcinoma", lower)

if (sum(is_normal) + sum(is_cancer) == length(sample_names) && sum(is_normal) > 0 && sum(is_cancer) > 0) {
  groups <- factor(ifelse(is_normal, "normal", "cancer"))
  message("Groups auto-detected from sample names.")
} else {
  message("Auto-detection failed. Please manually set groups to match sample order.")
  message("Sample names (index : name):")
  for (i in seq_along(sample_names)) cat(i, ":", sample_names[i], "\n")
  # STOP here so you can edit the script — replace the example below with correct counts/order
  stop("Edit the script: create a 'groups' vector that matches sample order (example provided in next comment).")
  # Example to use after editing (do not run until you set correct counts):
  # groups <- factor(c(rep("normal", 3), rep("cancer", 3)))  # <- EDIT this to match your samples
}
 
groups <- factor(c(rep("normal", 3), rep("cancer", 6)))
length(groups); ncol(expr_final)
normal_idx <- c(1,3,5)   # <-- replace with indices for normal samples
cancer_idx <- c(2,4,6)   # <-- replace with indices for cancer samples

# Build the groups vector in sample column order
groups <- rep(NA, ncol(expr_final))
groups[normal_idx] <- "normal"
groups[cancer_idx] <- "cancer"
groups <- factor(groups)
length(groups); ncol(expr_final)   # confirm equal
groups

# Build design and run limma
design <- model.matrix(~0 + groups)
colnames(design) <- levels(groups)
print(design)

fit <- lmFit(expr_final, design)
contrast_matrix <- makeContrasts(cancer_vs_normal = cancer - normal, levels = design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# Extract DEGs
deg_results <- topTable(fit2, coef = "cancer_vs_normal", number = Inf, adjust.method = "BH")
deg_results$adj.P.Val <- ifelse(is.na(deg_results$adj.P.Val) & "adj.PVal" %in% colnames(deg_results),
                                deg_results$adj.PVal, deg_results$adj.P.Val)

# Classify
deg_results$threshold <- ifelse(deg_results$adj.P.Val < 0.05 & deg_results$logFC > 1, "Upregulated",
                                ifelse(deg_results$adj.P.Val < 0.05 & deg_results$logFC < -1, "Downregulated", "No"))
up <- subset(deg_results, threshold == "Upregulated")
down <- subset(deg_results, threshold == "Downregulated")

# Save outputs
if (!dir.exists("Results")) dir.create("Results")
if (!dir.exists("Result_Plots")) dir.create("Result_Plots")

write.csv(deg_results, "Results/DEGs_Results.csv", row.names = TRUE)
write.csv(up, "Results/Upregulated_DEGs.csv", row.names = TRUE)
write.csv(down, "Results/Downregulated_DEGs.csv", row.names = TRUE)

cat("Upregulated:", nrow(up), "\nDownregulated:", nrow(down), "\n")

# Volcano
volcano_df <- deg_results
volcano_df$negLogAdjP <- -log10(volcano_df$adj.P.Val + 1e-300)
png("Result_Plots/volcano_plot.png", width = 2000, height = 1500, res = 300)
library(ggplot2)
ggplot(volcano_df, aes(x = logFC, y = negLogAdjP, color = threshold)) +
  geom_point(alpha = 0.6) +
  scale_color_manual(values = c("Upregulated"="red","Downregulated"="blue","No"="grey")) +
  theme_minimal() + labs(title="Volcano plot (cancer vs normal)", x="log2 Fold Change", y="-log10(adj.P.Val)")
dev.off()

# Heatmap top 25
top25 <- rownames(deg_results[order(deg_results$adj.P.Val), ])[1:25]
top25 <- top25[top25 %in% rownames(expr_final)]
if (length(top25) >= 2) {
  heat_data <- expr_final[top25, , drop = FALSE]
  heat_data_z <- t(scale(t(heat_data)))
  png("Result_Plots/heatmap_top25_DEGs.png", width = 2000, height = 1500, res = 300)
  library(pheatmap)
  pheatmap(heat_data_z, cluster_rows = TRUE, cluster_cols = TRUE, main = "Top 25 DEGs (scaled)")
  dev.off()
  cat("Heatmap and volcano saved in Result_Plots/\n")
} else {
  cat("Not enough genes for heatmap.\n")
}



design <- model.matrix(~0 + groups)
colnames(design) <- levels(groups)
fit <- lmFit(expr_final, design)

# Create contrast cancer vs normal and compute statistics
contrast <- makeContrasts(cancer_vs_normal = cancer - normal, levels = design)
fit2 <- contrasts.fit(fit, contrast)
fit2 <- eBayes(fit2)

# Extract all results
deg_results <- topTable(fit2, coef = "cancer_vs_normal", number = Inf, adjust.method = "BH")
head(deg_results)



if (!dir.exists("Result_Plots")) dir.create("Result_Plots")

# Volcano
volcano_df <- deg_results
volcano_df$negLogAdjP <- -log10(volcano_df$adj.P.Val + 1e-300)  # avoid Inf
png("Result_Plots/volcano_plot.png", width = 2000, height = 1500, res = 300)
ggplot(volcano_df, aes(x = logFC, y = negLogAdjP, color = threshold)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Upregulated"="red","Downregulated"="blue","No"="grey")) +
  theme_minimal() + labs(title="Volcano plot (cancer vs normal)", x="log2 Fold Change", y="-log10(adj.P.Val)")
dev.off()

# Heatmap top 25
top25 <- rownames(deg_results[order(deg_results$adj.P.Val), ])[1:25]
top25 <- top25[top25 %in% rownames(expr_final)]
if (length(top25) >= 2) {
  heat_data <- expr_final[top25, , drop = FALSE]
  heat_data_z <- t(scale(t(heat_data)))  # scale by row (gene)
  png("Result_Plots/heatmap_top25_DEGs.png", width = 2000, height = 1500, res = 300)
  pheatmap(heat_data_z, cluster_rows = TRUE, cluster_cols = TRUE, main = "Top 25 DEGs (scaled)")
  dev.off()
  message("Plots saved in Result_Plots/")
} else {
  message("Not enough genes for heatmap.")
}


1) Multiple probes can map to the same gene because microarray platforms include redundant probe sequences; duplicates were collapsed by averaging (limma::avereps).
2) Contrast performed: cancer_vs_normal (cancer minus normal).
3) Differential expression summary: Upregulated = <replace_with_n_up>, Downregulated = <replace_with_n_down> (adj.P.Val < 0.05 and |logFC| > 1).
