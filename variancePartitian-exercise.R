library(GEOquery)
library(Biobase)
library(variancePartition)
library(tidyverse)

getwd()
setwd("/Users/pete/Desktop/playground/variancePartitian-exercise")
getwd()

# create directory
dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

# data download
gse_cd4 <- getGEO("GSE56033", GSEMatrix = TRUE, destdir = "data/raw")
gse_cd14 <- getGEO("GSE56034", GSEMatrix = TRUE, destdir = "data/raw")

###################################################################
# 0. Data exploratory
###################################################################

gse_cd4 # 21727 features, 499 samples/ list
gse_cd14 # 21727 features, 485 samples/ list

# 0-1. extract ExpressionSet
eset_cd4 <- gse_cd4[[1]] # ExpressionSet
eset_cd14 <- gse_cd14[[1]] # ExpressionSet

eset_cd4
eset_cd14

# 0-2. expression matrix: row: gene/probe, col: sample
expr_cd4 <- exprs(eset_cd4)
expr_cd14 <- exprs(eset_cd14)

dim(expr_cd4) # 21727   499
dim(expr_cd14) # 21727   485

expr_cd4[1:5, 1:5]
expr_cd14[1:5, 1:5]

# 0-3. sample meta data (col in expression data)
meta_cd4 <- pData(eset_cd4)
meta_cd14 <- pData(eset_cd14)

dim(meta_cd4) # 499 44
dim(meta_cd14) # 485 44

colnames(meta_cd4)
meta_cd4 %>% head(3)
meta_cd14 %>% head(3)

# 0-3. feature/gene annotation: probe/gene annotation (row in expression data)
feat_cd4 <- fData(eset_cd4)
feat_cd14 <- fData(eset_cd14)

dim(feat_cd4)
colnames(feat_cd4)
dim(feat_cd14)
colnames(feat_cd14)
head(feat_cd4[, 1:10])

# 0-4. experiment & platform
experimentData(eset_cd4) # experiment
annotation(eset_cd4) # platform
experimentData(eset_cd14) # experiment
annotation(eset_cd14) # platform

# 0-5. overall object structure
# str(eset_cd4, max.level = 2)
# slotNames(eset_cd4)

###################################################################
# 1. Clean sample metadata
###################################################################
# GSM IDs are sample IDs. The title field contains the ImmVar donor
# label plus cell-type/run suffixes that need to be standardized.

# func1: clean to each dataset's metadata
clean_immvar_metadata <- function(meta, dataset_label) {
    # Step 1: Verify required columns exist: title, age (yrs):ch1, batch:ch1
    stopifnot("title" %in% colnames(meta))
    stopifnot("age (yrs):ch1" %in% colnames(meta))
    stopifnot("batch:ch1" %in% colnames(meta))

    # Step 2: Extract sex info (column name varies across GEO datasets)
    #   - Initialize all values to NA,
    sex_raw <- rep(NA_character_, nrow(meta))

    #   - Then coalesce in order: "gender:ch1" → "Sex:ch1"; fill NA samples from the next column
    if ("gender:ch1" %in% colnames(meta)) {
        sex_raw <- dplyr::coalesce(sex_raw, as.character(meta[["gender:ch1"]]))
    }

    if ("Sex:ch1" %in% colnames(meta)) {
        sex_raw <- dplyr::coalesce(sex_raw, as.character(meta[["Sex:ch1"]]))
    }

    # Step 3: Extract sample code - strip cell-type suffixes " [CD4]", " [CD14]" from title
    sample_code <- meta$title %>%
        stringr::str_remove(" \\[CD4\\]$") %>%
        stringr::str_remove(" \\[CD14\\]$")

    # Step 4: Extract individual ID - remove batch/run suffixes (BR1, TR2, etc.) and cell-type numbers (.4, .14)
    individual_id <- sample_code %>%
        stringr::str_remove("(BR|TR)[0-9]+$") %>%
        stringr::str_remove("\\.F?(4|14)$")

    # Step 5: Assemble cleaned metadata data frame
    #   - Promote rownames (GSM IDs) to a sample_id column
    #   - Convert raw GEO columns into standardized analysis variables
    #   - sex: normalize to "Male"/"Female" via str_to_title(), then factor
    #   - cell_type: map dataset_label to "CD4_T_cell" / "CD14_monocyte"
    cleaned <- meta %>%
        tibble::rownames_to_column("sample_id") %>%
        mutate(
            dataset = dataset_label,
            sample_code = sample_code,
            individual_id = individual_id,
            age = as.numeric(.data[["age (yrs):ch1"]]),
            batch = factor(.data[["batch:ch1"]]),
            sex = factor(stringr::str_to_title(sex_raw)),
            cell_type = factor(
                dplyr::case_when(
                    dataset_label == "CD4" ~ "CD4_T_cell",
                    dataset_label == "CD14" ~ "CD14_monocyte",
                    TRUE ~ dataset_label
                ),
                levels = c("CD4_T_cell", "CD14_monocyte")
            )
        )

    # Step 6: Integrity checks - no duplicate sample_id, no NA in key variables
    stopifnot(!anyDuplicated(cleaned$sample_id))
    stopifnot(!any(is.na(cleaned$individual_id)))
    stopifnot(!any(is.na(cleaned$batch)))
    stopifnot(!any(is.na(cleaned$cell_type)))

    cleaned
}

meta_cd4_clean <- clean_immvar_metadata(meta_cd4, "CD4")
meta_cd14_clean <- clean_immvar_metadata(meta_cd14, "CD14")

# check cleaning
meta_cd4_clean %>%
    select(sample_id, title, sample_code, individual_id, cell_type, age, sex, batch) %>%
    head(10)

meta_cd14_clean %>%
    select(sample_id, title, sample_code, individual_id, cell_type, age, sex, batch) %>%
    head(10)

###################################################################
# 2. Combine CD4 and CD14 expression matrices
###################################################################
# Rows are Affymetrix probe/transcript cluster IDs. Columns are GEO
# sample IDs. CD4 and CD14 use the same platform, so row order should
# match before column-binding.

# ARE THEY IDENTICAL IN THEIR ROW NAMES and order?
stopifnot(identical(rownames(expr_cd4), rownames(expr_cd14)))

expr_all <- cbind(expr_cd4, expr_cd14)

meta_all <- bind_rows(meta_cd4_clean, meta_cd14_clean) %>%
    as.data.frame()

rownames(meta_all) <- meta_all$sample_id
meta_all <- meta_all[colnames(expr_all), , drop = FALSE]

stopifnot(identical(colnames(expr_all), rownames(meta_all)))
stopifnot(all(is.finite(expr_all)))

dim(expr_all) # 21727, 984
table(meta_all$cell_type)
#    CD4_T_cell CD14_monocyte
#           499           485
length(unique(meta_all$individual_id)) # 524

individual_cell_counts <- meta_all %>%
    count(individual_id, cell_type, name = "n_samples") %>%
    tidyr::pivot_wider(
        names_from = cell_type,
        values_from = n_samples,
        values_fill = 0
    )

individual_cell_counts %>% head(10)
#  individual_id CD4_T_cell CD14_monocyte
#  1 IGTB10                 2             2
#  2 IGTB100                1             1
#  3 IGTB1004               1             1
#  4 IGTB1007               1             1
#  5 IGTB1009               1             1
#  6 IGTB1016               1             1

###################################################################
# 3. Clean feature annotation
###################################################################
# 7896740-style row IDs are Affymetrix transcript cluster/probe IDs.
# gene_assignment contains gene symbols and descriptions; extract a
# first-pass gene symbol for reporting and interpretation.

# func2:
extract_first_gene_symbol <- function(gene_assignment) {
    gene_symbol <- stringr::str_match(gene_assignment, " // ([^/]+) //")[, 2]
    stringr::str_trim(gene_symbol)
}

# feat_cd4: feat/gene annotation
feat_all <- feat_cd4 %>%
    tibble::rownames_to_column("probe_id") %>%
    mutate(
        gene_symbol = extract_first_gene_symbol(gene_assignment),
        chromosome = seqname,
        probe_start = RANGE_START,
        probe_stop = RANGE_STOP
    )

stopifnot(identical(feat_all$probe_id, rownames(expr_all)))

feat_all %>%
    select(probe_id, gene_symbol, chromosome, probe_start, probe_stop, category) %>%
    head(10)

#    probe_id  gene_symbol chromosome probe_start probe_stop category
# 1   7896740        OR4F4       chr1       69091      70008     main
# 2   7896742    LOC728323       chr1      334129     334296     main
# 3   7896744       OR4F29       chr1      367659     368597     main
# 4   7896750        MT-TD       chr1      568069     568136     main
# 5   7896754 LOC100287497       chr1      721406     721912     main

###################################################################
# 4. Save cleaned exploratory objects
###################################################################

write_csv(meta_all, "data/processed/immvar_sample_metadata_clean.csv")
write_csv(feat_all, "data/processed/immvar_feature_annotation_clean.csv")

saveRDS(expr_all, "data/processed/immvar_expression_all.rds")
saveRDS(meta_all, "data/processed/immvar_sample_metadata_clean.rds")
saveRDS(feat_all, "data/processed/immvar_feature_annotation_clean.rds")

###################################################################
# 5a. Basic QC summary
###################################################################
# sanity check / bookkeeping QC
qc_summary <- tibble::tibble(
    metric = c(
        "n_probes_before_filter",
        "n_samples_total",
        "n_cd4_samples",
        "n_cd14_samples",
        "n_unique_individuals",
        "n_individuals_with_cd4_and_cd14",
        "n_batches",
        "n_missing_age",
        "n_missing_sex",
        "n_missing_batch"
    ),
    value = c(
        nrow(expr_all),
        ncol(expr_all),
        sum(meta_all$cell_type == "CD4_T_cell"),
        sum(meta_all$cell_type == "CD14_monocyte"),
        length(unique(meta_all$individual_id)),
        sum(individual_cell_counts$CD4_T_cell > 0 & individual_cell_counts$CD14_monocyte > 0),
        length(unique(meta_all$batch)),
        sum(is.na(meta_all$age)),
        sum(is.na(meta_all$sex)),
        sum(is.na(meta_all$batch))
    )
)

qc_summary
write_csv(qc_summary, "results/tables/immvar_qc_summary.csv")

expr_distribution_summary <- tibble::tibble(
    statistic = c("min", "q1", "median", "mean", "q3", "max"),
    value = as.numeric(summary(as.vector(expr_all)))
)

expr_distribution_summary
write_csv(expr_distribution_summary, "results/tables/immvar_expression_distribution_summary.csv")

###################################################################
# 5b. QC Visualizations
###################################################################

# 5b-1. Density plot of expression values (all samples overlaid)
pdf("results/figures/immvar_expression_density.pdf", width = 8, height = 5)
plot(density(expr_all[, 1]),
    col = adjustcolor("grey50", 0.3), lwd = 0.3,
    main = "Expression Density per Sample (GEO normalized matrix)",
    xlab = "Normalized expression value", ylim = c(0, 0.8)
)
for (i in 2:ncol(expr_all)) {
    lines(density(expr_all[, i]), col = adjustcolor("grey50", 0.3), lwd = 0.3)
}
dev.off()

png("results/figures/immvar_expression_density.png", width = 1600, height = 1000, res = 200)
plot(density(expr_all[, 1]),
    col = adjustcolor("grey50", 0.3), lwd = 0.3,
    main = "Expression Density per Sample (GEO normalized matrix)",
    xlab = "Normalized expression value", ylim = c(0, 0.8)
)
for (i in 2:ncol(expr_all)) {
    lines(density(expr_all[, i]), col = adjustcolor("grey50", 0.3), lwd = 0.3)
}
dev.off()

# 5b-2. PCA colored by cell type and batch
pca_result <- prcomp(t(expr_all), center = TRUE, scale. = FALSE)
pca_df <- as.data.frame(pca_result$x[, 1:3]) %>%
    tibble::rownames_to_column("sample_id") %>%
    left_join(meta_all %>% select(sample_id, cell_type, batch, sex), by = "sample_id")

pct_var <- round(100 * summary(pca_result)$importance[2, 1:3], 1)

p_pca_cell <- ggplot(pca_df, aes(x = PC1, y = PC2, color = cell_type)) +
    geom_point(alpha = 0.6, size = 1.5) +
    labs(
        title = "PCA of Expression - colored by Cell Type",
        x = paste0("PC1 (", pct_var[1], "%)"),
        y = paste0("PC2 (", pct_var[2], "%)"),
        color = "Cell Type"
    ) +
    theme_minimal(base_size = 12)

p_pca_batch <- ggplot(pca_df, aes(x = PC1, y = PC2, color = batch)) +
    geom_point(alpha = 0.6, size = 1.5) +
    labs(
        title = "PCA of Expression - colored by Batch",
        x = paste0("PC1 (", pct_var[1], "%)"),
        y = paste0("PC2 (", pct_var[2], "%)"),
        color = "Batch"
    ) +
    theme_minimal(base_size = 12)

ggsave("results/figures/immvar_pca_celltype.pdf", p_pca_cell, width = 8, height = 6)
ggsave("results/figures/immvar_pca_celltype.png", p_pca_cell, width = 8, height = 6, dpi = 200)
ggsave("results/figures/immvar_pca_batch.pdf", p_pca_batch, width = 8, height = 6)
ggsave("results/figures/immvar_pca_batch.png", p_pca_batch, width = 8, height = 6, dpi = 200)

# 5b-3. Per-sample median expression boxplot by batch
sample_medians <- tibble::tibble(
    sample_id = colnames(expr_all),
    median_expr = apply(expr_all, 2, median)
) %>%
    left_join(meta_all %>% select(sample_id, batch, cell_type), by = "sample_id")

p_batch_box <- ggplot(sample_medians, aes(x = batch, y = median_expr, fill = cell_type)) +
    geom_boxplot(outlier.size = 0.8, alpha = 0.7) +
    labs(
        title = "Per-sample Median Expression by Batch",
        x = "Batch",
        y = "Median log2 Expression",
        fill = "Cell Type"
    ) +
    theme_minimal(base_size = 12)

ggsave("results/figures/immvar_batch_median_boxplot.pdf", p_batch_box, width = 8, height = 5)
ggsave("results/figures/immvar_batch_median_boxplot.png", p_batch_box, width = 8, height = 5, dpi = 200)
