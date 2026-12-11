library(GEOquery)
library(Biobase)
library(variancePartition)
library(tidyverse)

# func0: changed from hardcoding
get_script_dir <- function() {
    script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(script_arg) > 0) {
        script_path <- sub("^--file=", "", script_arg[[1]])
        return(dirname(normalizePath(script_path, mustWork = TRUE)))
    }

    frame_files <- vapply(sys.frames(), function(frame) {
        # Use source() metadata when the script is run from another R session.
        if (!is.null(frame$ofile)) {
            frame$ofile
        } else {
            NA_character_
        }
    }, character(1))
    frame_files <- frame_files[!is.na(frame_files)]
    if (length(frame_files) > 0) {
        return(dirname(normalizePath(frame_files[[1]], mustWork = TRUE)))
    }

    if (file.exists("variancePartition-exercise.R")) {
        return(getwd())
    }

    parent_project_dir <- file.path(getwd(), "variancePartition-exercise")
    parent_project_script <- file.path(parent_project_dir, "variancePartition-exercise.R")
    if (file.exists(parent_project_script)) {
        return(normalizePath(parent_project_dir, mustWork = TRUE))
    }

    stop("Run this script from the variancePartition-exercise project directory.")
}

project_dir <- get_script_dir()
setwd(project_dir)
# checking again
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

expr_all_raw <- cbind(expr_cd4, expr_cd14)

meta_all <- bind_rows(meta_cd4_clean, meta_cd14_clean) %>%
    as.data.frame()

rownames(meta_all) <- meta_all$sample_id
meta_all <- meta_all[colnames(expr_all_raw), , drop = FALSE]

stopifnot(identical(colnames(expr_all_raw), rownames(meta_all)))
stopifnot(all(is.finite(expr_all_raw)))

# Matches the response Rmd statement: RMA workflow exported on a 2^ scale.
# GEO reports the submitted matrix as RMA-normalized output on a 2^ scale.
# Convert to log2 scale before QC, PCA, and variancePartition modeling.
# A very small number of background-corrected values are < 1, so floor them
# at 1 before log2 transformation and report how many were affected.
n_expr_values_below_one <- sum(expr_all_raw < 1)
fraction_expr_values_below_one <- n_expr_values_below_one / length(expr_all_raw)
expr_all <- log2(pmax(expr_all_raw, 1))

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

# func2: Extract the first gene symbol from the Affymetrix gene_assignment annotation.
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

saveRDS(expr_all_raw, "data/processed/immvar_expression_all_raw_2scale.rds")
saveRDS(expr_all, "data/processed/immvar_expression_all_log2.rds")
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
        "n_missing_batch",
        "n_expression_values_below_one_before_log2",
        "fraction_expression_values_below_one_before_log2"
    ),
    value = c(
        as.character(nrow(expr_all)),
        as.character(ncol(expr_all)),
        as.character(sum(meta_all$cell_type == "CD4_T_cell")),
        as.character(sum(meta_all$cell_type == "CD14_monocyte")),
        as.character(length(unique(meta_all$individual_id))),
        as.character(sum(individual_cell_counts$CD4_T_cell > 0 & individual_cell_counts$CD14_monocyte > 0)),
        as.character(length(unique(meta_all$batch))),
        as.character(sum(is.na(meta_all$age))),
        as.character(sum(is.na(meta_all$sex))),
        as.character(sum(is.na(meta_all$batch))),
        as.character(n_expr_values_below_one),
        sprintf("%.6f", fraction_expr_values_below_one)
    )
)

qc_summary
write_csv(qc_summary, "results/tables/immvar_qc_summary.csv")

expression_transform_summary <- tibble::tibble(
    metric = c(
        "source_scale",
        "analysis_transform",
        "values_below_one_before_log2",
        "fraction_values_below_one_before_log2"
    ),
    value = c(
        "GEO RMA output on 2^ scale",
        "log2(pmax(raw_value, 1))",
        as.character(n_expr_values_below_one),
        sprintf("%.6f", fraction_expr_values_below_one)
    )
)

expression_transform_summary
write_csv(expression_transform_summary, "results/tables/immvar_expression_transform_summary.csv")

expr_distribution_summary <- tibble::tibble(
    statistic = c("min", "q1", "median", "mean", "q3", "max"),
    value = as.numeric(summary(as.vector(expr_all)))
)

expr_distribution_summary
#   statistic value
#   <chr>     <dbl>
# 1 min        0
# 2 q1         5.86
# 3 median     7.05
# 4 mean       7.13
# 5 q3         8.29
# 6 max       14.6
write_csv(expr_distribution_summary, "results/tables/immvar_expression_distribution_summary.csv")

###################################################################
# 5b. QC Visualizations
###################################################################

# 5b-1. Density plot of log2 expression values (all samples overlaid)
density_list <- lapply(seq_len(ncol(expr_all)), function(i) density(expr_all[, i]))
density_ymax <- max(vapply(density_list, function(d) max(d$y), numeric(1)))
density_xlim <- range(vapply(density_list, function(d) range(d$x), numeric(2)))

pdf("results/figures/immvar_expression_density.pdf", width = 8, height = 5)
old_par <- par(mar = c(4.2, 4.2, 0.7, 0.8))
plot(density_list[[1]],
    col = adjustcolor("grey50", 0.3), lwd = 0.3,
    main = "",
    xlab = "log2 normalized expression",
    xlim = density_xlim,
    ylim = c(0, density_ymax * 1.05)
)
for (i in 2:length(density_list)) {
    lines(density_list[[i]], col = adjustcolor("grey50", 0.3), lwd = 0.3)
}
par(old_par)
dev.off()

png("results/figures/immvar_expression_density.png", width = 1600, height = 1000, res = 200)
old_par <- par(mar = c(4.2, 4.2, 0.7, 0.8))
plot(density_list[[1]],
    col = adjustcolor("grey50", 0.3), lwd = 0.3,
    main = "",
    xlab = "log2 normalized expression",
    xlim = density_xlim,
    ylim = c(0, density_ymax * 1.05)
)
for (i in 2:length(density_list)) {
    lines(density_list[[i]], col = adjustcolor("grey50", 0.3), lwd = 0.3)
}
par(old_par)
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
        x = paste0("PC1 (", pct_var[1], "%)"),
        y = paste0("PC2 (", pct_var[2], "%)"),
        color = "Cell Type"
    ) +
    theme_minimal(base_size = 12)

p_pca_batch <- ggplot(pca_df, aes(x = PC1, y = PC2, color = batch)) +
    geom_point(alpha = 0.6, size = 1.5) +
    labs(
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

###################################################################
# 6. Filter expression matrix for variancePartition
# input: expr_all, feat_all
# output: expr_filt, feat_filt
###################################################################
# expr_all is the log2-transformed analysis matrix created from the GEO
# 2^ scale matrix in Section 2. Here we remove probes with zero or
# non-finite variance, which cannot contribute to variance decomposition.

# 6-1. Check variance of each probe in the log2 analysis matrix.
probe_variance <- apply(expr_all, 1, var, na.rm = TRUE)
keep_probes <- is.finite(probe_variance) & probe_variance > 0 # logical index vector
keep_probes %>% head(3)
# 7896740 7896742 7896744
#    TRUE    TRUE    TRUE

table(keep_probes) # 21727

# 6-2. filter by probe_id (explicit join, safe for tibbles)
kept_probe_ids <- names(keep_probes)[keep_probes]
expr_filt <- expr_all[kept_probe_ids, , drop = FALSE]
feat_filt <- feat_all %>% filter(probe_id %in% kept_probe_ids)

stopifnot(identical(rownames(expr_filt), feat_filt$probe_id))
stopifnot(identical(colnames(expr_filt), rownames(meta_all)))

saveRDS(expr_filt, "data/processed/immvar_expression_filtered.rds")
saveRDS(feat_filt, "data/processed/immvar_feature_annotation_filtered.rds")

###################################################################
# 7. Prepare variancePartition model input (model-ready preprocessing)
###################################################################
# Model design follows the paper logic: estimate how much expression
# variation is explained by cell type, individual, sex, age, and batch.
# variancePartition expects categorical variance components to be modeled
# consistently as random effects; age stays fixed because it is continuous.

# 7-1. Set metadata types for the model.
meta_model <- meta_all %>%
    mutate(
        individual_id = factor(individual_id), # categorical variable
        batch = factor(batch), # categorical variable
        cell_type = factor(cell_type), # categorical variable
        sex = factor(sex), # categorical variable
        age = as.numeric(age) # continuous variable
    )
# 7-2. setting variables used for model
model_variables <- c("individual_id", "batch", "cell_type", "sex", "age")

# 7-3. removing samples with missing values in model variables
complete_model_samples <- complete.cases(meta_model[, model_variables])

# summary
model_sample_exclusion_summary <- tibble::tibble(
    metric = c(
        "n_samples_before_model_filter",
        "n_samples_excluded_missing_model_covariates",
        "n_samples_used_for_model"
    ),
    value = c(
        as.character(nrow(meta_model)),
        as.character(sum(!complete_model_samples)),
        as.character(sum(complete_model_samples))
    )
)

model_sample_exclusion_summary
# 1 n_samples_before_model_filter                 984
# 2 n_samples_excluded_missing_model_covariates    46
# 3 n_samples_used_for_model                      938

write_csv(model_sample_exclusion_summary, "results/tables/immvar_model_sample_exclusion_summary.csv")

# 7-4. getting Objs for model(expr_model & meta_model)!!
expr_model <- expr_filt[, complete_model_samples, drop = FALSE]
meta_model <- meta_model[complete_model_samples, , drop = FALSE] %>%
    droplevels() # dropping levels for cell_type, sex, batch, individual_id to remove unused levels

saveRDS(expr_model, "data/processed/immvar_expression_model_input.rds")
saveRDS(meta_model, "data/processed/immvar_sample_metadata_model_input.rds")

# 7-5. checking order, variables, NA in Objs.
stopifnot(identical(colnames(expr_model), rownames(meta_model))) # order check
stopifnot(all(c("individual_id", "batch", "cell_type", "sex", "age") %in% colnames(meta_model))) # variable check
stopifnot(!anyNA(meta_model[, model_variables])) # NA check

# 7-6. Setting model.
# NOTE: cell_type and sex each have only 2 levels. Random effect variance
# estimates from 2 levels are imprecise (effectively 1 degree of freedom),
# but variancePartition (Hoffman & Schadt 2016) explicitly supports this
# and the ImmVar paper uses the same approach. Mention this limitation in
# the final report.
form <- ~ age + (1 | cell_type) + (1 | sex) + (1 | batch) + (1 | individual_id)

form
summary(meta_model[, c("cell_type", "sex", "age", "batch", "individual_id")])

#          cell_type       sex           age       batch    individual_id
#  CD4_T_cell   :453   Female:541   Min.   : 9.0   1:151   IGTB125 :  6
#  CD14_monocyte:485   Male  :397   1st Qu.:22.0   2: 60   IGTB126 :  5
#                                   Median :27.0   3:167   IGTB10  :  4
#                                   Mean   :30.3   4:247   IGTB1021:  4
#                                   3rd Qu.:38.0   5:197   IGTB1037:  4
#                                   Max.   :56.0   6:116   IGTB107 :  4
#                                                          (Other) :911

###################################################################
# 8. Test-run variancePartition on a small probe subset
###################################################################
# Use a small subset first to check that the model is valid before
# running the full 21k-probe analysis.

# Compatibility patch for variancePartition 1.38.1 with lme4 2.0.x.
# lme4::findbars() now warns because it moved to reformulas, and
# variancePartition treats the warning as an initial model failure.

# func3: Detect whether a formula contains random-effect terms such as (1 | batch).
patched_is_mixed_model_formula <- function(formula) {
    length(reformulas::findbars(stats::as.formula(formula))) > 0
}

# func4: Replace variancePartition's internal mixed-model detector with the compatible version above.
patch_variancepartition_lme4_compat <- function() {
    if (!requireNamespace("reformulas", quietly = TRUE)) {
        return(invisible(FALSE))
    }

    vp_ns <- asNamespace("variancePartition")
    patched_fun <- patched_is_mixed_model_formula
    environment(patched_fun) <- vp_ns

    unlockBinding(".isMixedModelFormula", vp_ns)
    assign(".isMixedModelFormula", patched_fun, envir = vp_ns)
    lockBinding(".isMixedModelFormula", vp_ns)

    invisible(TRUE)
}

patch_variancepartition_lme4_compat()

# Keep the test subset reproducible across reruns.
set.seed(20260623)
n_test_probes <- min(200, nrow(expr_model))
test_probe_ids <- sample(rownames(expr_model), n_test_probes)

var_part_test <- fitExtractVarPartModel(
    expr_model[test_probe_ids, , drop = FALSE],
    form,
    meta_model
)

var_part_test %>% head()

# PDF
pdf("results/figures/immvar_variancePartition_test_plot.pdf", width = 8, height = 5)
print(plotVarPart(sortCols(var_part_test)))
dev.off()

# PNG
png("results/figures/immvar_variancePartition_test_plot.png", width = 1600, height = 1000, res = 200)
print(plotVarPart(sortCols(var_part_test)))
dev.off()

saveRDS(var_part_test, "results/tables/immvar_variancePartition_test.rds")

###################################################################
# 9. Full variancePartition run
###################################################################
# Run the full analysis automatically if the cached result is absent or stale.
# This may take time.

analysis_cache_version <- "log2_pmax1_v1"
full_result_path <- "results/tables/immvar_variancePartition_full.rds"
full_cache_metadata_path <- "results/tables/immvar_variancePartition_full_metadata.rds"

full_cache_metadata <- if (file.exists(full_cache_metadata_path)) {
    tryCatch(readRDS(full_cache_metadata_path), error = function(e) NULL)
} else {
    NULL
}

full_cache_is_current <- file.exists(full_result_path) &&
    !is.null(full_cache_metadata) &&
    identical(full_cache_metadata$analysis_cache_version, analysis_cache_version)

RUN_FULL_VARPART <- !full_cache_is_current

if (RUN_FULL_VARPART) {
    message("No current cached full variancePartition result found; running full model.")
    var_part_full <- fitExtractVarPartModel(expr_model, form, meta_model)

    var_part_full_df <- as.data.frame(var_part_full) %>%
        tibble::rownames_to_column("probe_id") %>%
        left_join(
            feat_filt %>% select(probe_id, gene_symbol, chromosome, category),
            by = "probe_id"
        )

    write_csv(var_part_full_df, "results/tables/immvar_variancePartition_full.csv")
    saveRDS(var_part_full, full_result_path)
    saveRDS(
        list(
            analysis_cache_version = analysis_cache_version,
            expression_transform = "log2(pmax(raw_value, 1))",
            n_expr_values_below_one = n_expr_values_below_one,
            fraction_expr_values_below_one = fraction_expr_values_below_one,
            n_model_probes = nrow(expr_model),
            n_model_samples = ncol(expr_model)
        ),
        full_cache_metadata_path
    )

    # 9-1. Overall variance partition violin plot
    pdf("results/figures/immvar_variancePartition_full_plot.pdf", width = 8, height = 5)
    print(plotVarPart(sortCols(var_part_full)))
    dev.off()

    png("results/figures/immvar_variancePartition_full_plot.png", width = 1600, height = 1000, res = 200)
    print(plotVarPart(sortCols(var_part_full)))
    dev.off()
} else {
    message("Using current cached full variancePartition result.")
}

###################################################################
# 10. Interpret variancePartition results
###################################################################
# Load saved results if not in memory (e.g. restarting after full run)
if (!exists("var_part_full")) {
    if (file.exists(full_result_path)) {
        var_part_full <- readRDS(full_result_path)
    } else {
        message("No full run results found. Re-run Section 9 to generate the cached full result.")
    }
}

# Load filtered feature annotation if Section 10 is run in a fresh R session.
if (!exists("feat_filt")) {
    feat_filt <- readRDS("data/processed/immvar_feature_annotation_filtered.rds")
}

if (exists("var_part_full")) {
    # 10-1. Median variance explained by each component
    var_components <- c("age", "cell_type", "sex", "batch", "individual_id", "Residuals")
    median_var <- apply(var_part_full[, var_components], 2, median)
    mean_var <- apply(var_part_full[, var_components], 2, mean)

    variance_summary <- tibble::tibble(
        component = var_components,
        median_pct = round(median_var * 100, 2),
        mean_pct = round(mean_var * 100, 2)
    ) %>% arrange(desc(median_pct))

    variance_summary
    write_csv(variance_summary, "results/tables/immvar_variance_component_summary.csv")

    # 10-2. Top 20 genes by each variance component
    if (!exists("var_part_full_df")) {
        var_part_full_df <- as.data.frame(var_part_full) %>%
            tibble::rownames_to_column("probe_id") %>%
            left_join(
                feat_filt %>% select(probe_id, gene_symbol, chromosome, category),
                by = "probe_id"
            )
    }

    for (comp in c("cell_type", "individual_id", "batch", "sex", "age")) {
        top_genes <- var_part_full_df %>%
            arrange(desc(.data[[comp]])) %>%
            select(probe_id, gene_symbol, chromosome, all_of(comp)) %>%
            head(20)

        cat("\n=== Top 20 genes by", comp, "===\n")
        print(top_genes)

        write_csv(
            top_genes,
            paste0("results/tables/immvar_top20_genes_by_", comp, ".csv")
        )
    }

    # 10-3. Violin plot per component (individual panels)
    var_long <- var_part_full_df %>%
        select(probe_id, gene_symbol, all_of(var_components)) %>%
        tidyr::pivot_longer(
            cols = all_of(var_components),
            names_to = "component",
            values_to = "variance_fraction"
        )

    p_violin <- ggplot(var_long, aes(
        x = reorder(component, -variance_fraction, FUN = median),
        y = variance_fraction
    )) +
        geom_violin(fill = "steelblue", alpha = 0.7) +
        geom_boxplot(width = 0.1, outlier.size = 0.5) +
        labs(
            title = "Variance Explained by Each Component (ImmVar, all probes)",
            x = "Component",
            y = "Fraction of Variance Explained"
        ) +
        theme_minimal(base_size = 13) +
        theme(axis.text.x = element_text(angle = 30, hjust = 1))

    ggsave("results/figures/immvar_variance_violin_all.pdf", p_violin, width = 8, height = 5)
    ggsave("results/figures/immvar_variance_violin_all.png", p_violin, width = 8, height = 5, dpi = 200)
}
# === Top 20 genes by cell_type ===
#    probe_id gene_symbol chromosome cell_type
# 1   7905571      S100A9       chr1 0.9952303
# 2   7959834      GLT1D1      chr12 0.9949762
# 3   7914950       CSF3R       chr1 0.9949345
# 4   8134814       PILRA       chr7 0.9948672
# 5   8039096      NLRP12      chr19 0.9948093

# === Top 20 genes by individual_id ===
#    probe_id  gene_symbol     chromosome individual_id
# 1   7903765        GSTM1           chr1     0.8728841
# 2   8071051 LOC100233156          chr21     0.8433484
# 3   8071044 LOC100233156          chrUn     0.8356068
# 4   8141791      POLR2J3           chr7     0.7640790
# 5   8177120 LOC100233156           chrY     0.7392286

# === Top 20 genes by batch ===
#    probe_id gene_symbol chromosome      batch
# 1   8100827         IGJ       chr4 0.33779605
# 2   8176624       DDX3Y       chrY 0.18533809
# 3   8177137         UTY       chrY 0.18272254
# 4   7912136        UTS2       chr1 0.14852776
# 5   8176375      RPS4Y1       chrY 0.11733316

# === Top 20 genes by sex ===
#    probe_id gene_symbol chromosome       sex
# 1   8176384         ZFY       chrY 0.8785382
# 2   8177232       KDM5D       chrY 0.8728417
# 3   8176460        PRKY       chrY 0.8090769
# 4   8176719      EIF1AY       chrY 0.7649694
# 5   8176375      RPS4Y1       chrY 0.7158042
# 6   8176730      RPS4Y2       chrY 0.7109053
# 7   8177137         UTY       chrY 0.6835469
# 8   8176698      TXLNGY       chrY 0.6747038

# === Top 20 genes by age ===
#    probe_id gene_symbol chromosome        age
# 1   8054254        AFF3       chr2 0.10164974
# 2   7925452       GREM2       chr1 0.09483945
# 3   8092765      MB21D2       chr3 0.08506800
# 4   7939383       PRR5L      chr11 0.06242253
# 5   7952641    ARHGAP32      chr11 0.06111857
