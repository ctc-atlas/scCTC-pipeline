# =============================================================================
# scripts/audit/build_platform_refs_curate.R
# -----------------------------------------------------------------------------
# 平台分层健康 ref 的样本 curation（provenance 驱动，非手猜——见过往反复踩坑）。
# 读 all-samples config 的 samples(id+platform)，resolve source/chip，分区打印。
#
# ⚠️ 三个已知 resolver 雷（全部显式处理，别再踩）：
#   1. 平台值多样：config 用 droplet / microwell / xingeyuan_v3；xingeyuan/新格元 = microwell。→ 归一化。
#   2. NA source（CTC 不在 snapshot）≠ 健康：只纳入**正向确认健康**，NA/患者一律排除。
#   3. 配对 microwell 健康被误标患者：RM2603{16,17,18,23,24}-2/-4 与 droplet -1/-3 同健康 donor，
#      RM260506-* 健康。→ 显式白名单 override（**仅这些**；RM260414/417/420/421 的 -2/-4 是真患者）。
#
# 健康判定 = source∈{健康对照, spike-in} 或 在白名单。spike-in 样本只取 Ref_* WBC 区室
# （R/10 的 CNV_Z 门已排掉 spike 进去的癌系）。芯片决定淋巴资格：Q6/WBC-sort 供 T/B/NK；
# Q115 大细胞分选只供髓系/中性粒 → lymph_only 白名单 = 芯片能解析淋巴的健康样本。
#
# 用法: ~/miniconda3/envs/sc_env/bin/Rscript scripts/audit/build_platform_refs_curate.R [all_samples_config.yaml]
# =============================================================================
suppressMessages({ library(yaml); source("R/report/sample_provenance.R") })
`%||%` <- function(a,b) if(is.null(a)||(length(a)==1&&is.na(a))) b else a
say <- function(...) message(sprintf(...))

a <- commandArgs(trailingOnly=TRUE)
CFG <- if(length(a)>0) a[[1]] else "configs/run_config_all_samples_20260602.yaml"
cfg <- yaml::read_yaml(CFG)
snaps <- sort(Sys.glob("docs/snapshots/scRNA-seq-list-*.csv"), decreasing=TRUE)

prov1 <- function(sid){
  for(v in unique(c(sid, gsub("_","-",sid)))) for(sp in snaps){
    p <- tryCatch(resolve_sample_provenance(v, snapshot_path=sp), error=function(e) NULL)
    if(!is.null(p) && nzchar(p$platform_cn %||% "")) return(p)
  }
  list(sample_type=NA,source=NA,chip=NA,platform_cn=NA)
}
# 归一化平台 → {droplet, microwell}（与 R/05 选择器一致）
platn <- function(p) if(grepl("dapu|达普|droplet",p,ignore.case=T)) "droplet" else
                     if(grepl("xingeyuan|新格元|microwell",p,ignore.case=T)) "microwell" else NA
chipn <- function(c) if(is.na(c)||!nzchar(c)) "S5" else if(grepl("Q115",c)) "Q115" else if(grepl("Q6",c)) "Q6" else if(grepl("ficol",c,ignore.case=T)) "ficoll" else "S5"
resolves_lymph <- function(chip) chip != "Q115"   # Q115 大细胞分选不能解析淋巴
# 已知健康白名单（override resolver 误标）：仅这些系列的配对版是同健康 donor
HEALTHY_WL <- "^RM2603(16|17|18|23|24)-[1-4]$|^RM260506-[1-4]$"

rows <- list()
for(s in cfg$samples){
  sid <- s$id
  f <- sprintf("%s/%s/processed/%s_normalized.rds", cfg$out_dir %||% Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), sid, sid)
  p <- prov1(sid); src <- p$source %||% NA
  plat <- platn(s$platform %||% ""); chip <- chipn(p$chip)
  wl <- grepl(HEALTHY_WL, sid)
  # 健康分类
  hclass <- if(wl) "白名单健康" else if(!is.na(src) && src=="健康对照") "健康对照" else
            if(!is.na(src) && src=="spike-in") "spike-in" else
            if(!is.na(src) && grepl("患者|肿瘤|组织|tissue|patient",src)) "患者" else "未知NA"
  rows[[sid]] <- data.frame(sid=sid, platform=plat %||% NA, chip=chip, src=src %||% NA,
    hclass=hclass, processed=file.exists(f), resolves_lymph=resolves_lymph(chip),
    stringsAsFactors=FALSE)
}
d <- do.call(rbind, rows)
HEALTHY_CLASSES <- c("白名单健康","健康对照","spike-in")
cand <- d[d$processed & d$hclass %in% HEALTHY_CLASSES & !is.na(d$platform), ]

say("\n=== 健康分类汇总(processed=%d) ===", sum(d$processed))
print(table(hclass=d$hclass, processed=d$processed))
say("\n纳入健康候选: %d（droplet=%d, microwell=%d）", nrow(cand),
    sum(cand$platform=="droplet"), sum(cand$platform=="microwell"))

for(plt in c("droplet","microwell")){
  sub <- cand[which(cand$platform==plt), ]
  say("\n── %s 健康 ref 候选 (%d 样本) ──", plt, nrow(sub))
  if(nrow(sub)) print(sub[order(sub$resolves_lymph, sub$chip, sub$sid), c("sid","chip","src","hclass","resolves_lymph")], row.names=FALSE)
  say("   芯片: %s | 可解析淋巴(进 lymph_only): %d",
      paste(sprintf("%s=%d",names(table(sub$chip)),table(sub$chip)),collapse=" "), sum(sub$resolves_lymph))
}

saveRDS(d, "/tmp/platform_ref_curate.rds")
write.csv(cand, "/tmp/platform_ref_candidates.csv", row.names=FALSE)
say("\n（候选存 /tmp/platform_ref_candidates.csv；确认分区后再生成 build config + 跑 R/10）")
