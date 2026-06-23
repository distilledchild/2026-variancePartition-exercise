library(GEOquery)
library(Biobase)
library(variancePartition)
library(tidyverse)

getwd()
setwd("/Users/pete/Desktop/playground/variancePartitian-exercise")
getwd()

# create directory
# dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
# dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
# dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
# dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

# data download
gse_cd4 <- getGEO("GSE56033", GSEMatrix = TRUE, destdir = "data/raw")
gse_cd14 <- getGEO("GSE56034", GSEMatrix = TRUE, destdir = "data/raw")

gse_cd4
gse_cd14

eset_cd4 <- gse_cd4[[1]]
eset_cd14 <- gse_cd14[[1]]

eset_cd4
eset_cd14

###################################################################
# 0. Data exploratory
###################################################################
# 0-1. expression matrix: gene/probe expression matrix
expr_cd4 <- exprs(eset_cd4)
expr_cd14 <- exprs(eset_cd14)

dim(expr_cd4) # 21727   499
dim(expr_cd14) # 21727   485

expr_cd4[1:5, 1:5]
expr_cd14[1:5, 1:5]

# 0-2. sample meta data
meta_cd4 <- pData(eset_cd4)
meta_cd14 <- pData(eset_cd14)

dim(meta_cd4)
dim(meta_cd14)

colnames(meta_cd4)
meta_cd4 %>% head(3)
meta_cd14 %>% head(3)

# 0-3. feature/gene annotation: probe/gene annotation
feat_cd4 <- fData(eset_cd4)
feat_cd14 <- fData(eset_cd14)

dim(feat_cd4)
colnames(feat_cd4)
head(feat_cd4[, 1:10])

# 0-4. experiment & platform
experimentData(eset_cd4) # experiment
annotation(eset_cd4) # platform

# 0-5. overall object structure
str(eset_cd4, max.level = 2)
slotNames(eset_cd4)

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

    # Step 3: Extract sample code — strip cell-type suffixes " [CD4]", " [CD14]" from title
    sample_code <- meta$title %>%
        stringr::str_remove(" \\[CD4\\]$") %>%
        stringr::str_remove(" \\[CD14\\]$")

    # Step 4: Extract individual ID — remove batch/run suffixes (BR1, TR2, etc.) and cell-type numbers (.4, .14)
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

    # Step 6: Integrity checks — no duplicate sample_id, no NA in key variables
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

stopifnot(identical(rownames(expr_cd4), rownames(expr_cd14)))

expr_all <- cbind(expr_cd4, expr_cd14)

meta_all <- bind_rows(meta_cd4_clean, meta_cd14_clean) %>%
    as.data.frame()

rownames(meta_all) <- meta_all$sample_id
meta_all <- meta_all[colnames(expr_all), , drop = FALSE]

stopifnot(identical(colnames(expr_all), rownames(meta_all)))
stopifnot(all(is.finite(expr_all)))

dim(expr_all)
table(meta_all$cell_type)
length(unique(meta_all$individual_id))

individual_cell_counts <- meta_all %>%
    count(individual_id, cell_type, name = "n_samples") %>%
    tidyr::pivot_wider(
        names_from = cell_type,
        values_from = n_samples,
        values_fill = 0
    )

individual_cell_counts %>% head(10)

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

###################################################################
# 4. Save cleaned exploratory objects
###################################################################

write_csv(meta_all, "data/processed/immvar_sample_metadata_clean.csv")
write_csv(feat_all, "data/processed/immvar_feature_annotation_clean.csv")

saveRDS(expr_all, "data/processed/immvar_expression_all.rds")
saveRDS(meta_all, "data/processed/immvar_sample_metadata_clean.rds")
saveRDS(feat_all, "data/processed/immvar_feature_annotation_clean.rds")

###################################################################
# 5. Basic QC summary
###################################################################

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
