#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(stats)
})

option_list <- list(
  make_option(c("--expr"), type="character", help="expression.csv with Gene (+ Description) + sample columns"),
  make_option(c("--viral"), type="character", help="viral_load.csv with sample, viral_copy_number"),
  make_option(c("--meta"), type="character", help="metadata.csv with sample + grouping column"),
  make_option(c("--group_col"), type="character", default="serotype", help="Column to group by (e.g., serotype)"),
  make_option(c("--method"), type="character", default="pearson", help="pearson or spearman")
)
opt <- parse_args(OptionParser(option_list=option_list))

dir.create("outputs", recursive = TRUE, showWarnings = FALSE)

expr <- readr::read_csv(opt$expr, show_col_types = FALSE)
stopifnot("Gene" %in% names(expr))
if (!"Description" %in% names(expr)) expr$Description <- NA_character_

viral <- readr::read_csv(opt$viral, show_col_types = FALSE)
meta  <- readr::read_csv(opt$meta, show_col_types = FALSE)

names(viral) <- make.names(names(viral))
names(meta)  <- make.names(names(meta))

if (!"sample" %in% names(viral)) stop("viral_load.csv must include 'sample' column")
if (!"viral_copy_number" %in% names(viral)) stop("viral_load.csv must include 'viral_copy_number' column")
if (!"sample" %in% names(meta)) stop("metadata.csv must include 'sample' column")
if (!opt$group_col %in% names(meta)) stop(paste0("metadata.csv must include group column: ", opt$group_col))

sample_cols <- setdiff(names(expr), c("Gene", "Description"))

long_expr <- expr %>%
  pivot_longer(cols = all_of(sample_cols), names_to = "sample", values_to = "expr")

joined <- long_expr %>%
  inner_join(viral %>% select(sample, viral_copy_number), by = "sample") %>%
  inner_join(meta %>% select(sample, group = all_of(opt$group_col)), by = "sample")

cor_by_group <- joined %>%
  group_by(Gene, Description, group) %>%
  summarise(
    n = sum(!is.na(expr) & !is.na(viral_copy_number)),
    cor_test = list({
      x <- expr
      y <- viral_copy_number
      if (sum(!is.na(x) & !is.na(y)) < 3) return(NULL)
      suppressWarnings(cor.test(x, y, method = opt$method))
    }),
    .groups = "drop"
  ) %>%
  mutate(
    r = map_dbl(cor_test, ~ if (is.null(.x)) NA_real_ else unname(.x$estimate)),
    pval = map_dbl(cor_test, ~ if (is.null(.x)) NA_real_ else .x$p.value)
  ) %>%
  group_by(group) %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  ungroup() %>%
  select(Gene, Description, group, r, pval, padj, n)

readr::write_csv(cor_by_group, "outputs/correlation_by_group_long.csv")

groups <- sort(unique(cor_by_group$group))
cor_wide <- cor_by_group %>%
  select(Gene, Description, group, r, pval, padj) %>%
  pivot_wider(names_from = group, values_from = c(r, pval, padj), names_sep = "_")

ordered_cols <- c("Gene", "Description")
for (g in groups) {
  ordered_cols <- c(ordered_cols, paste0("r_", g), paste0("pval_", g), paste0("padj_", g))
}
ordered_cols <- ordered_cols[ordered_cols %in% names(cor_wide)]
cor_wide <- cor_wide %>% select(all_of(ordered_cols))

readr::write_csv(cor_wide, "outputs/correlation_by_group_wide.csv")
capture.output(sessionInfo(), file = "outputs/sessionInfo_correlations.txt")

message("✅ Correlations complete: outputs/correlation_by_group_wide.csv")
