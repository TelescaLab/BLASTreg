# =============================================================================
# TCGA TMB data for the application in the paper: PanCancer Atlas.
#
# Every cancer type comes from its "*_tcga_pan_can_atlas_2018" study, which has
# one batch-normalized RNA-seq profile (Illumina HiSeq RNASeqV2, RSEM) and TMB
# computed the same way for all cancers. (An earlier version of this script used
# the "*_tcga_pub" studies, whose expression profiles were not processed
# uniformly across cancers.)
#
# 16 cancer types; genes from the FoundationOne panel (cancerGeneList.tsv).
# Expression is saved as raw RSEM; the analysis uses log2(x + 1).
#
# Run from the repository root:  Rscript TCGA/get_TCGA_Data.R
# Output: TCGA/TMB_F1CDX_pancan.rds  (named list, one data frame per study:
#         sampleId, TMB_NONSYNONYMOUS, then one column per gene)
# =============================================================================

suppressPackageStartupMessages({
  library(TCGAretriever)
  library(data.table)
  library(dplyr)
  library(tidyr)
})

# FoundationOne genes (Cancer Gene List TSV)
CGL <- data.table::fread("TCGA/cancerGeneList.tsv", sep = "\t")
q_genes <- CGL[`FOUNDATION ONE` == "Yes", `Hugo Symbol`]

# Cancer types used in the analysis
codes <- c("hnsc", "blca", "brca", "coadread", "gbm", "kirc", "kich", "laml",
           "luad", "lusc", "ov", "prad", "stad", "thca", "ucec", "sarc")
csids <- paste0(codes, "_tcga_pan_can_atlas_2018")

get_study <- function(cs) {
  # TMB from the clinical data (all samples)
  cli <- get_clinical_data(csid = cs, case_list_id = paste0(cs, "_all"))
  cli <- cli[, c("sampleId", "TMB_NONSYNONYMOUS")]
  cli$TMB_NONSYNONYMOUS <- as.numeric(cli$TMB_NONSYNONYMOUS)

  # Batch-normalized RSEM for samples with RNA-seq V2 data
  rna <- get_molecular_data(case_list_id = paste0(cs, "_rna_seq_v2_mrna"),
                            gprofile_id  = paste0(cs, "_rna_seq_v2_mrna"),
                            glist        = q_genes)
  # A gene symbol can map to two Entrez IDs; keep the first row per symbol
  rna <- rna[!duplicated(rna$hugoGeneSymbol), ]
  rna_wide <- rna %>%
    pivot_longer(-c("entrezGeneId", "hugoGeneSymbol", "type"),
                 names_to = "sampleId", values_to = "exp") %>%
    select(-entrezGeneId, -type) %>%
    mutate(exp = as.numeric(exp)) %>%
    pivot_wider(names_from = hugoGeneSymbol, values_from = exp)

  out <- inner_join(cli, rna_wide, by = "sampleId")
  # One sample per patient: primary tumors only (TCGA sample type 01; 03 = primary blood cancer, LAML)
  out <- out[grepl("-0[13]$", out$sampleId), ]
  message(sprintf("%-32s n = %d", cs, nrow(out)))
  as.data.frame(out)
}

dat <- setNames(lapply(csids, get_study), csids)

# Genes present in every study
gene_cols <- Reduce(intersect, lapply(dat, function(d) setdiff(names(d), c("sampleId", "TMB_NONSYNONYMOUS"))))
gene_cols <- intersect(q_genes, gene_cols)   # keep panel order
dat <- lapply(dat, function(d) {
  d <- d[, c("sampleId", "TMB_NONSYNONYMOUS", gene_cols)]
  d[complete.cases(d), , drop = FALSE]
})

# Drop genes with > 80% zeros in any study
bad <- Reduce(union, lapply(dat, function(d) {
  z <- vapply(d[gene_cols], function(g) mean(g == 0), numeric(1))
  names(z)[z > 0.80]
}))
if (length(bad) > 0) {
  message("Dropping ", length(bad), " zero-heavy genes: ", paste(bad, collapse = ", "))
  dat <- lapply(dat, function(d) d[, setdiff(names(d), bad)])
}

message(sprintf("Saved %d studies, %d genes; n per study: %s", length(dat),
                ncol(dat[[1]]) - 2, paste(sapply(dat, nrow), collapse = ", ")))
saveRDS(dat, "TCGA/TMB_F1CDX_pancan.rds")
