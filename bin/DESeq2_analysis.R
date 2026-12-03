library(DESeq2)
library(tibble)
library(argparse)
library(tidyr)
library(tibble)
library(dplyr)
library(ggplot2)
library(edgeR)
options(future.globals.maxSize = 20 * 1024^3)  # 5 GB
set.seed(42)  # for reproducibility
# make base theme for ggplot with white background and larger text
base_theme <- theme(
  panel.background = element_rect(fill = "white", color = NA),
  plot.background = element_rect(fill = "white", color = NA),
  panel.border = element_rect(color = "black", fill = NA),
  axis.line = element_line(color = "black"),
  axis.ticks = element_line(color = "black"),
  legend.background = element_rect(fill = "white", color = NA),
  legend.key = element_rect(fill = "white", color = NA)
)

.self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(.self)), "..", "config", "repo_paths.R"))  # config/paths.env

parser = argparse::ArgumentParser(description = "Run DESeq2 analysis on pseudobulk matrix")
parser$add_argument("--pseudobulk_matrix", type = "character", default=paste0(repo_root(), "/work/8d/b5bc86c3709c83c30a573c6f8e5346/sncg.GABAergic.cortical.interneuron_pseudobulk_matrix.tsv.gz"),
					help = "Path to the pseudobulk matrix tsv gzipped file.")

parser$add_argument("--metadata", type = "character",
					default=paste0(repo_root(), "/gemma/metadata"),
					help = "Path to metadata (directory if mode is gemma, or file if mode is manual).")

parser$add_argument("--mode", type = "character", default="gemma",
          help = "Mode of analysis, either 'gemma' or 'manual'. If gemma, use Individual_ID, otherwise use Sample_ID.")

parser$add_argument("--cell_type", type = "character", default="sncg.GABAergic.cortical.interneuron",
          help = "Cell type to analyze, e.g., 'lamp5GABAergiccorticalinterneuron")

parser$add_argument("--relevant_samples", type = "character", default=NULL,
          help = "Path to a file with relevant samples to filter the pseudobulk matrix. If NULL, all samples are used.")

parser$add_argument("--filter_genes", type = "logical", default=FALSE,
          help = "Whether to apply gene filtering (default: FALSE). Set to TRUE to apply gene filtering.")

args = parser$parse_args()
pseudobulk_matrix_path <- args$pseudobulk_matrix
mode <- args$mode
cell_type <- args$cell_type
relevant_samples_path <- args$relevant_samples
filter_genes <- args$filter_genes  # default to TRUE



# metadata processing ---------------------------------------------------
if (!is.null(relevant_samples_path)) {
relevant_samples <- read.table(relevant_samples_path, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
relevant_samples <- relevant_samples$V1  # extract the first column
message("Relevant samples:", paste(relevant_samples, collapse = ", "))
} else {
  relevant_samples <- NULL
  message("No relevant samples provided, using all samples.")
}

if (mode == "gemma") {
  metadata_files <- list.files(args$metadata, full.names = TRUE, pattern = ".tsv")
  metadata_list <- lapply(metadata_files, function(x) {
    df <- read.table(x, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
    df$Cohort <- gsub("_sample_meta.tsv", "", basename(x))  # extract cohort name from file path
    df[] <- lapply(df, as.character)  # convert all columns to character

    return(df)
  })
  # Combine while filling missing columns with NA
  metadata <- bind_rows(metadata_list)
} else if (mode == "manual") {
  # read the metadata file directly
  metadata <- read.table(args$metadata, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
} else {
  stop("Mode must be either 'gemma' or 'manual'.")
}
# make all controls the same
metadata$Disorder <- as.character(metadata$Disorder)
metadata$Disorder[metadata$Disorder == "control"] <- "Control"  # make sure control is capitalized

metadata$Age_death <- as.character(metadata$Age_death)
metadata$Age_death[metadata$Age_death == "NaN"] <- NA  # replace NaN with NA
metadata$Age_death <- as.numeric(gsub("\\+", "", metadata$Age_death))

rownames(metadata) <- metadata$Individual_ID


# pseudobulk processing ----------------------------------------------------

# read the pseudobulk matrix
pseudobulk_matrix <- read.table(pseudobulk_matrix_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

rownames(pseudobulk_matrix) <- pseudobulk_matrix$feature_name
pseudobulk_matrix <- pseudobulk_matrix[, -which(colnames(pseudobulk_matrix)=="feature_name")]  # remove the feature_name column

# remove leading "X" from column names
colnames(pseudobulk_matrix) <- gsub("^X", "", colnames(pseudobulk_matrix))

# remove empty samples
libsizes <- colSums(pseudobulk_matrix)
# filter out samples with lib size = 0
bad_samples <- names(libsizes[libsizes == 0])                 
# print message
if (length(bad_samples) > 0) {
  pseudobulk_matrix <- pseudobulk_matrix[, !colnames(pseudobulk_matrix) %in% bad_samples]
  message("Removed samples with 0 library sizes: ", paste(bad_samples, collapse = ", "))
}

#get matching samples ---------------------------------------------------------
matching_samples <- intersect(rownames(metadata), colnames(pseudobulk_matrix))

if (length(relevant_samples) > 0) {
  matching_samples <- intersect(matching_samples, relevant_samples)  # filter to relevant samples if provided
}
# print message
message("Matching samples:", paste(matching_samples, collapse = ", "))


# put them in the same order
filtered_metadata <- metadata[matching_samples, ]
pseudobulk_matrix <- pseudobulk_matrix[, matching_samples]

# fill NA in metadata with "Unknown" for categorical variables
# fill with median for numeric variables
filtered_metadata$RIN <- as.numeric(as.character(filtered_metadata$RIN))
filtered_metadata$RIN[is.na(filtered_metadata$RIN)] <- median(filtered_metadata$RIN, na.rm = TRUE)

# do this for PMI
filtered_metadata$PMI <- as.numeric(as.character(filtered_metadata$PMI))
filtered_metadata$PMI[is.na(filtered_metadata$PMI)] <- median(filtered_metadata$PMI, na.rm = TRUE)


# ----------pre filtering of  pseudobulk matrix----------------------


# Filtering: CPM normalization to filter out lowly expressed genes (<0.5 in <30% of samples) and donors with <50 cells detected. 
# After filtering, cell types with <16 samples also removed

# Gene filter
cpm_mat <- cpm(pseudobulk_matrix, log = FALSE)

# removes genes with less than 0.5 CPM in at least 30% of samples
if (filter_genes) {
  keep_genes <- rowSums(cpm_mat > 0.5) >= 0.3 * ncol(pseudobulk_matrix)
} else {
  keep_genes <- rep(TRUE, nrow(cpm_mat))
}

pseudobulk_matrix <- pseudobulk_matrix[keep_genes, ]

# remove genes with less than 20 total counts across all samples
pseudobulk_matrix <- pseudobulk_matrix[rowSums(pseudobulk_matrix) >= 20, ]


if (mode == "gemma") {
  formula = as.formula("~Disorder  + Age_death + PMI + Biological_Sex + X1000G_ancestry")

} else if (mode == "manual") {
  formula = as.formula("~Disorder  + Age_death + PMI + Biological_Sex + X1000G_ancestry + avg_UMI_sample")
}
# create DESeq2 object ----------------
dds <- DESeqDataSetFromMatrix(
  countData = as.matrix(pseudobulk_matrix),
  colData = filtered_metadata,
  # need to add average UMI at earlier step
  design = formula # genotype missing
  # not sure if average umi should be per sample or per sample*cell type
  # add other covariates from manuscript
)

# rachel changes ---------------------------------------------------
dds$Disorder <- relevel(dds$Disorder, ref = "Control")

dds <- estimateSizeFactors(dds, type = "poscounts")
dds <- DESeq(dds)

se <- SummarizedExperiment(log2(counts(dds, normalized=TRUE) + 1),
                           colData=colData(dds))
# the call to DESeqTransform() is needed to
# trigger our plotPCA method.

png("cohort_pca.png", width = 800, height = 800)
plotPCA( DESeqTransform(se), intgroup = c("Cohort") )
dev.off()

# -------model diagnostics and quality control plots ----------------

png("dispersion_plot.png", width = 800, height = 600)
plotDispEsts(dds)
dev.off()

cooks <- assays(dds)[["cooks"]]
max_cooks <- apply(cooks, 1, max, na.rm = TRUE)
png("cooks_distance_histogram.png", width = 800, height = 600)
hist(max_cooks, breaks = 100, main = "Max Cook’s Distance per Gene")
dev.off()


# ----------- differential expression plots ----------------

# Get all relevant result names (e.g., Disorder_X_vs_Control)
res_names <- resultsNames(dds)

# Create empty list to store results
res_list <- list()
df_list <- list()

# Loop through result names
for (res_name in res_names) {
  outdir <- res_name %>% gsub(".tsv", "", .) 
  dir.create(outdir, recursive = TRUE)
  # Get results
  res <- results(dds, name = res_name)
  res_list[[res_name]] <- res

  # Save MA plot
  png(file.path(outdir, "ma_plot.png"), width = 800, height = 600)
  DESeq2::plotMA(res, main = paste(res_name))
  dev.off()

  # Convert to data frame
  df <- as.data.frame(res)
  df <- df[order(df$pvalue), ]
  df_list[[res_name]] <- df

  # P-value histogram
  p <- ggplot(df, aes(x = pvalue)) +
    geom_histogram(bins = 50, fill = "gray", color = "black") +
    labs(title = paste("P-value Distribution:", res_name),
         x = "P-value", y = "Frequency") +
    base_theme

  ggsave(file.path(outdir, "pvalue_dist.png"), plot = p, width = 8, height = 6)

  # plot fold change histogram
  p <- ggplot(df, aes(x = log2FoldChange)) +
    geom_histogram(bins = 50, fill = "gray", color = "black") +
    labs(title = paste("Log2 Fold Change Distribution:", res_name),
         x = "Log2 Fold Change", y = "Frequency") +
    base_theme
  ggsave(file.path(outdir, "log2_fold_change_dist.png"), plot = p, width = 8, height = 6)


  # sort by p-value and save DF
  df <- df %>%
    arrange(pvalue) %>% 
    mutate(gene = rownames(df)) %>%
    mutate(cell_type = cell_type) %>%
    select(gene, everything()) # move gene names to the first column
  

  filename <- paste0(res_name,"_",cell_type, "_results.tsv")
  write.table(df, file = file.path(outdir, filename), sep = "\t", quote = FALSE, row.names = FALSE)
}

