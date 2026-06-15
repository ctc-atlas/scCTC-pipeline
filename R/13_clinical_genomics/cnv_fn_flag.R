#!/usr/bin/env Rscript
# R/13_clinical_genomics/cnv_fn_flag.R
# -----------------------------------------------------------------------------
# Tier-1 微孔假阴不一致 flag（设计：docs/improvement/todo/microwell_mutation_gate_design_20260606.md）。
#
# Post-hoc 对账（**不改任何细胞的 CNV_Verify_Status，无 R/06 改序**）：对一个微孔样本，若
#   (a) Verified_Tumor == 0，且
#   (b) 有 ≥MIN 个**强表达肿瘤候选**（非 Ref_* 身份 + CNV_Evidence_Class==Expression_Only_CNV
#       + CNV_Verify_Status==Not_Evaluated + CNV_Z_Score > Z_BAR），且
#   (c) 该患者的临床突变池/样本 call 报告了 ≥1 个 Detected driver，
# 则发 sample-level review flag `CNV_FN_SUSPECT_MUTATION_POSITIVE`：正交突变证据指示有癌，但 CNV
# 验证返回 0（很可能平台驱动假阴，见 findings doc）。仅供人工复核，不自动改判。
#
# 突变 visibility=原始 BAM 碱基覆盖比，独立于 CNV 管线 → 真正交。gate 自带保护：健康样本无
# Detected driver → 不触发（对误标健康 HD_* 安全）。
#
# 用法:
#   Rscript R/13_clinical_genomics/cnv_fn_flag.R --config <cfg.yaml> [--sample SID | --all] [--out <csv>]
#   阈值: --z-bar (默认 8) --min-candidates (默认 5)
# =============================================================================
suppressMessages({ library(yaml) })
`%||%` <- function(a,b) if(is.null(a)||(length(a)==1&&is.na(a))) b else a
RES <- Sys.getenv("SCRNA_ANA_OUT_DIR", Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"))

parse_args <- function(a){ o<-list(); i<-1
  while(i<=length(a)){ k<-a[[i]]; if(startsWith(k,"--")){ n<-sub("^--","",k)
    v<-TRUE; if(i+1<=length(a)&&!startsWith(a[[i+1]],"--")){v<-a[[i+1]];i<-i+1}; o[[n]]<-v }; i<-i+1 }; o }
cli <- parse_args(commandArgs(trailingOnly=TRUE))
cfg_path <- cli$config %||% Sys.getenv("SCRNA_CONFIG_PATH","")
if(cfg_path=="") stop("--config required")
cfg <- yaml::read_yaml(cfg_path)
Z_BAR   <- as.numeric(cli$`z-bar` %||% 8)
MIN_CAND<- as.integer(cli$`min-candidates` %||% 3)   # ≥3 强候选成簇（抗单细胞噪声）;可配

# 核心判定抽到可 source 的 cnv_fn_flag_core.R（standalone CLI 与主报告 page7e 共用，
# 单一真理源；本文件只保留 CLI 编排）。脚本相对路径 source，对 CWD 鲁棒。
.this_dir <- tryCatch(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), error = function(e) ".")
source(file.path(.this_dir, "cnv_fn_flag_core.R"))

flag_sample <- function(s)
  cnv_fn_flag_for_sample(s$id, s$platform, s$patient_id %||% NA, RES,
                         z_bar = Z_BAR, min_cand = MIN_CAND)

samples <- if(!is.null(cli$sample)) Filter(function(s) s$id==cli$sample, cfg$samples) else cfg$samples
flags <- do.call(rbind, lapply(samples, function(s) tryCatch(flag_sample(s), error=function(e)NULL)))

if(is.null(flags) || nrow(flags)==0){
  message("[cnv-fn-flag] 无样本触发 flag（微孔 + VT=0 + ≥",MIN_CAND," 强候选 + Detected driver）。")
} else {
  message(sprintf("[cnv-fn-flag] %d 个微孔样本触发假阴疑似 flag（VT=0 但突变确证有癌）:", nrow(flags)))
  print(flags[, c("sample_id","patient","n_strong_candidates","max_candidate_cnv_z","detected_drivers")], row.names=FALSE)
  out <- cli$out %||% file.path(RES, "_cnv_fn_flags", sprintf("cnv_fn_flags_%s.csv", format(Sys.time(),"%Y%m%dT%H%M%SZ")))
  dir.create(dirname(out), showWarnings=FALSE, recursive=TRUE)
  write.csv(flags, out, row.names=FALSE)
  message("[cnv-fn-flag] → ", out)
  message("[cnv-fn-flag] 注：仅 review flag，未改任何细胞 CNV_Verify_Status。")
}
