#!/usr/bin/env Rscript
# Patient-level clinical addendum for exploratory joint Numbat results.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(gridExtra)
  library(grid)
  library(showtext)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0 || is.na(x)) y else x

parse_args <- function(args) {
  out <- list()
  i <- 1L
  while (i <= length(args)) {
    key <- args[[i]]
    if (startsWith(key, "--")) {
      name <- sub("^--", "", key)
      val <- TRUE
      if (i + 1L <= length(args) && !startsWith(args[[i + 1L]], "--")) {
        val <- args[[i + 1L]]
        i <- i + 1L
      }
      out[[name]] <- val
    }
    i <- i + 1L
  }
  out
}

split_csv <- function(x) trimws(strsplit(x, ",", fixed = TRUE)[[1]])

fmt_num <- function(x, digits = 2) {
  ifelse(is.na(x), "NA", format(round(as.numeric(x), digits), nsmall = digits, trim = TRUE))
}

theme_report <- function(base_size = 10) {
  theme_minimal(base_size = base_size, base_family = "notosans") +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = base_size + 2),
      axis.text.x = element_text(angle = 35, hjust = 1)
    )
}

make_table <- function(df, fontsize = 8) {
  tableGrob(df, rows = NULL, theme = ttheme_minimal(
    base_size = fontsize,
    base_family = "notosans",
    core = list(fg_params = list(fontsize = fontsize)),
    colhead = list(fg_params = list(fontface = "bold", fontsize = fontsize))
  ))
}

# 统一样本头（resolve_sample_provenance_multi）；标准 Rscript，cwd/SCRNA_REPO_ROOT 兜底定位。
local({
  for (p in c(Sys.getenv("SCRNA_REPO_ROOT", ""), ".")) {
    cand <- if (nzchar(p)) file.path(p, "R/report/sample_provenance.R") else
              "R/report/sample_provenance.R"
    if (file.exists(cand)) { source(cand); break }
  }
})

args <- parse_args(commandArgs(trailingOnly = TRUE))
base_dir <- args$base_dir %||% Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results")
patient_id <- args$patient_id %||% "PT_RM260417"
samples <- split_csv(args$samples %||% "RM260417-1,RM260417-2,RM260417-3,RM260417-4")
joint_dir <- args$joint_dir %||% file.path(base_dir, patient_id, "numbat_highconf")
out_dir <- args$out_dir %||% file.path(base_dir, patient_id, "reports")
timestamp <- args$timestamp %||% format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

font_dir <- file.path(Sys.getenv("SCRNA_REPO_ROOT", normalizePath(".")), "assets", "fonts")
font_add("notosans",
         regular = file.path(font_dir, "NotoSansSC-Regular.ttf"),
         bold = file.path(font_dir, "NotoSansSC-Bold.ttf"))
showtext_auto()

required <- c(
  file.path(joint_dir, "clone_post_annotated.tsv"),
  file.path(joint_dir, "joint_numbat_summary.csv"),
  file.path(joint_dir, "suspect_compartment_summary.csv"),
  file.path(joint_dir, "segs_consensus_non_neutral.tsv")
)
missing <- required[!file.exists(required)]
if (length(missing) > 0) stop("Missing required joint outputs:\n", paste(missing, collapse = "\n"))

joint_summary <- fread(file.path(joint_dir, "joint_numbat_summary.csv"))
joint_cp <- fread(file.path(joint_dir, "clone_post_annotated.tsv"))
suspect_summary <- fread(file.path(joint_dir, "suspect_compartment_summary.csv"))
seg_nn <- fread(file.path(joint_dir, "segs_consensus_non_neutral.tsv"))

rare_list <- lapply(samples, function(sid) {
  path <- file.path(base_dir, sid, "processed", paste0(sid, "_Verified_Rare_Cells_R.csv"))
  if (!file.exists(path)) return(NULL)
  x <- fread(path)
  if (!"sample_id" %in% names(x)) x[, sample_id := sid]
  x
})
rare <- rbindlist(rare_list, fill = TRUE)

rare_counts <- rare[!is.na(Final_Subtype), .N, by = .(sample_id, Final_Subtype)]
setorder(rare_counts, sample_id, -N)

ctc_rows <- joint_cp[input_role == "suspect" & grepl("CTC|LP-CTC|mCTC|TEC", Final_Subtype)]
sample_joint <- ctc_rows[, .(
  n = .N,
  tumor_n = sum(compartment_opt == "tumor" | p_cnv >= 0.5, na.rm = TRUE),
  median_p_cnv = median(p_cnv, na.rm = TRUE),
  high_p_cnv_n = sum(p_cnv >= 0.8, na.rm = TRUE)
), by = .(sample_id, Final_Subtype)]
sample_joint[, tumor_fraction := tumor_n / n]
setorder(sample_joint, sample_id, Final_Subtype)

ctc_only <- ctc_rows[Final_Subtype == "CTC (Circulating Tumor Cell)", .(
  CTC_n = .N,
  joint_tumor_n = sum(compartment_opt == "tumor" | p_cnv >= 0.5, na.rm = TRUE),
  median_p_cnv = median(p_cnv, na.rm = TRUE),
  high_p_cnv_n = sum(p_cnv >= 0.8, na.rm = TRUE)
), by = sample_id]
ctc_only[, joint_tumor_fraction := joint_tumor_n / CTC_n]
setorder(ctc_only, sample_id)

joint_overview <- data.frame(
  指标 = c("输入样本", "候选细胞范围", "joint cells", "joint tumor cells",
         "joint normal cells", "tumor clone count", "mean p_cnv in tumor",
         "non-neutral CNV segments", "CNV burden Mb"),
  数值 = c(
    paste(samples, collapse = ", "),
    "Verified_Tumor CTC/LP-CTC/mCTC/TEC; pooled WBC reference",
    joint_summary$cells[1],
    joint_summary$tumor_cells[1],
    joint_summary$normal_cells[1],
    joint_summary$clone_count[1],
    fmt_num(joint_summary$mean_p_cnv_tumor[1], 3),
    joint_summary$non_neutral_seg_n[1],
    fmt_num(joint_summary$non_neutral_mb[1], 2)
  ),
  check.names = FALSE
)

ctc_table <- copy(ctc_only)
ctc_table[, `:=`(
  median_p_cnv = fmt_num(median_p_cnv, 3),
  joint_tumor_fraction = paste0(round(100 * joint_tumor_fraction), "%")
)]
setnames(ctc_table,
         c("sample_id", "CTC_n", "joint_tumor_n", "median_p_cnv", "high_p_cnv_n", "joint_tumor_fraction"),
         c("样本", "classic CTC", "joint tumor", "median p_cnv", "p_cnv>=0.8", "joint tumor比例"))

subtype_table <- copy(sample_joint)
subtype_table[, `:=`(
  median_p_cnv = fmt_num(median_p_cnv, 3),
  tumor_fraction = paste0(round(100 * tumor_fraction), "%")
)]
setnames(subtype_table,
         c("sample_id", "Final_Subtype", "n", "tumor_n", "median_p_cnv", "high_p_cnv_n", "tumor_fraction"),
         c("样本", "候选亚群", "n", "joint tumor", "median p_cnv", "p_cnv>=0.8", "joint tumor比例"))

seg_table <- copy(seg_nn)
if (nrow(seg_table) > 0) {
  keep_cols <- intersect(c("CHROM", "seg_start", "seg_end", "cnv_state_post", "LLR_sample", "seg_length", "n_genes", "n_snps"), names(seg_table))
  seg_table <- seg_table[, ..keep_cols]
  if ("seg_length" %in% names(seg_table)) seg_table[, seg_length_Mb := fmt_num(seg_length / 1e6, 2)]
  if ("LLR_sample" %in% names(seg_table)) seg_table[, LLR_sample := fmt_num(LLR_sample, 2)]
}

prov_multi <- tryCatch(
  if (exists("resolve_sample_provenance_multi")) resolve_sample_provenance_multi(samples) else NULL,
  error = function(e) NULL)
prov_md_line <- if (!is.null(prov_multi))
  gsub("\n", "  ·  ", render_provenance_header_lines(prov_multi)) else NA_character_

summary_text <- c(
  sprintf("# %s joint Numbat clinical addendum", patient_id),
  "",
  sprintf("Generated: %s UTC", timestamp),
  if (!is.na(prov_md_line)) c("", prov_md_line) else character(0),
  "",
  "## Interpretation",
  "",
  "- This addendum is an exploratory patient-level CNV evidence layer, not a replacement for single-sample clinical reports.",
  "- The high-confidence joint run used only Verified_Tumor CTC/LP-CTC/mCTC/TEC candidates and pooled WBC reference.",
  sprintf("- In RM260417-2, %d/%d classic CTCs were assigned to the joint tumor compartment (median p_cnv %s).",
          ctc_only[sample_id == "RM260417-2", joint_tumor_n], ctc_only[sample_id == "RM260417-2", CTC_n],
          fmt_num(ctc_only[sample_id == "RM260417-2", median_p_cnv], 3)),
  sprintf("- In RM260417-4, %d/%d classic CTCs were assigned to the joint tumor compartment (median p_cnv %s).",
          ctc_only[sample_id == "RM260417-4", joint_tumor_n], ctc_only[sample_id == "RM260417-4", CTC_n],
          fmt_num(ctc_only[sample_id == "RM260417-4", median_p_cnv], 3)),
  "- The detected joint CNV backbone is limited, dominated by a chr16 deletion segment; interpret as supportive rather than definitive standalone evidence.",
  "- The overall transcriptomic pattern remains more consistent with NSCLC adenocarcinoma-like epithelial tumor cells than SCLC or squamous NSCLC; EGFR mutation status cannot be determined from this scRNA expression/CNV workflow.",
  ""
)

md_file <- file.path(out_dir, paste0("clinical_addendum_", patient_id, "_joint_numbat_", timestamp, ".md"))
writeLines(summary_text, md_file)

pdf_file <- file.path(out_dir, paste0("clinical_addendum_", patient_id, "_joint_numbat_", timestamp, ".pdf"))
pdf(pdf_file, width = 11, height = 8.5)

grid.newpage()
grid.text(paste0(patient_id, " joint Numbat clinical addendum"),
          x = 0.05, y = 0.94, just = "left",
          gp = gpar(fontfamily = "notosans", fontface = "bold", fontsize = 18))
grid.text("Exploratory pooled-reference, high-confidence candidate analysis",
          x = 0.05, y = 0.89, just = "left",
          gp = gpar(fontfamily = "notosans", fontsize = 10))
if (!is.na(prov_md_line)) {
  grid.text(prov_md_line, x = 0.05, y = 0.855, just = "left",
            gp = gpar(fontfamily = "notosans", fontsize = 9, col = "#1a3a5c"))
}
grid.draw(make_table(joint_overview, fontsize = 9))

grid.newpage()
grid.text("Classic CTC support by sample", x = 0.05, y = 0.94, just = "left",
          gp = gpar(fontfamily = "notosans", fontface = "bold", fontsize = 16))
grid.draw(make_table(ctc_table, fontsize = 9))

grid.newpage()
p <- ggplot(ctc_only, aes(x = sample_id, y = joint_tumor_fraction, fill = sample_id)) +
  geom_col(width = 0.65, color = "grey20") +
  geom_text(aes(label = paste0(joint_tumor_n, "/", CTC_n)), vjust = -0.4, family = "notosans", size = 3.6) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1.08)) +
  scale_fill_manual(values = c("#3B6EA8", "#C55A11", "#4C8C4A", "#8B5CA6")) +
  labs(x = NULL, y = "Joint tumor fraction", title = "High-confidence joint Numbat support in classic CTCs") +
  theme_report(11) +
  theme(legend.position = "none")
print(p)

grid.newpage()
grid.text("Candidate subtype joint Numbat summary", x = 0.05, y = 0.95, just = "left",
          gp = gpar(fontfamily = "notosans", fontface = "bold", fontsize = 15))
grid.draw(make_table(subtype_table, fontsize = 7))

grid.newpage()
grid.text("Non-neutral consensus CNV segments", x = 0.05, y = 0.95, just = "left",
          gp = gpar(fontfamily = "notosans", fontface = "bold", fontsize = 15))
if (nrow(seg_table) > 0) {
  grid.draw(make_table(seg_table, fontsize = 8))
} else {
  grid.text("No non-neutral segment retained.", gp = gpar(fontfamily = "notosans", fontsize = 11))
}

grid.newpage()
grid.text("Interpretation notes", x = 0.05, y = 0.94, just = "left",
          gp = gpar(fontfamily = "notosans", fontface = "bold", fontsize = 16))
notes <- paste(
  "1. This addendum should be read together with the four single-sample clinical reports.",
  "2. The joint result supports RM260417-2 and RM260417-4 classic CTCs as sharing a tumor-like CNV posterior with the malignant context from RM260417-1/-3.",
  "3. Because the retained joint CNV backbone is narrow, this is supportive orthogonal evidence rather than a standalone diagnosis.",
  "4. The scRNA data support NSCLC adenocarcinoma-like epithelial tumor biology more than SCLC or squamous NSCLC; EGFR mutation status remains not directly callable.",
  sep = "\n"
)
grid.text(notes, x = 0.06, y = 0.84, just = c("left", "top"),
          gp = gpar(fontfamily = "notosans", fontsize = 11), default.units = "npc")

dev.off()

message("[patient-addendum] wrote: ", pdf_file)
message("[patient-addendum] wrote: ", md_file)
