# =============================================================================
# R/report/clinical_genomics_pdf/pages/page1_summary.R — Page 1: 临床总结
# =============================================================================
# 镜像 R/report/pdf/pages/page1_summary.R 的设计。
# 此页是 "executive summary"：明确列出
#   1. 我们测试了什么（mutation panel 内容 + fusion panel 状态）
#   2. 检测结果总览（计数）
#   3. 检出的突变（完整临床细节）
#   4. 未检出但已扫描的位点（按基因分组，紧凑列表）
#   5. 解读建议
#
# 设计原则:
#   - 临床医生 / 多学科 MDT 一眼看明白"测了什么"和"找到了什么"
#   - 不依赖第 2 页表格也能拿到主要结论
#   - 用单 textGrob 整段输出，避免 grid.layout 行高错位
# =============================================================================

render_cg_page1_summary <- function(dt, title, subtitle, is_pool, base_family) {
  n_total       <- nrow(dt)
  n_detected    <- sum(dt$call_code == "DETECTED")
  n_wt          <- sum(dt$call_code == "WILD_TYPE")
  n_invisible   <- sum(dt$call_code == "POSITION_INVISIBLE")
  n_insufficient<- sum(dt$call_code == "INSUFFICIENT_COV")

  # 统一样本溯源头（样本类型/来源/芯片/平台）。单样本 title=SID；pool 用 samples_pooled 合并。
  prov <- tryCatch({
    if (is_pool && "samples_pooled" %in% names(dt)) {
      sids <- unique(unlist(strsplit(paste(dt$samples_pooled, collapse = ";"), ";")))
      sids <- sids[nzchar(sids)]
      if (length(sids) > 0) resolve_sample_provenance_multi(sids)
      else resolve_sample_provenance(title)
    } else resolve_sample_provenance(title)
  }, error = function(e) NULL)
  prov_text <- if (!is.null(prov)) render_provenance_header_lines(prov) else NULL

  # ── 1. Metadata block ───────────────────────────────────────────────────
  build_meta_lines <- function() {
    lines <- character()
    add <- function(text) lines <<- c(lines, text)
    if (!is.null(prov_text)) add(prov_text)
    add(sprintf("报告范围: %s",
                if (is_pool) "患者级合并 (Patient-level pool)" else "单样本 (Single sample)"))
    if (nzchar(subtitle)) add(sprintf("背景信息: %s", subtitle))
    add(sprintf("报告生成时间: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")))
    if (is_pool && "n_samples_pooled" %in% names(dt)) {
      pool_info <- dt[n_samples_pooled > 0,
        .(uniq_samples = paste(unique(unlist(strsplit(samples_pooled, ";"))), collapse = ", "),
          uniq_platforms = paste(unique(unlist(strsplit(platforms_pooled, ";"))), collapse = ", "))][1]
      if (nrow(pool_info) > 0 && !is.na(pool_info$uniq_samples)) {
        add(sprintf("纳入样本: %s", pool_info$uniq_samples))
        add(sprintf("涉及平台: %s", pool_info$uniq_platforms))
      }
    }
    paste(lines, collapse = "\n")
  }

  # ── 2. Scope block — 列出 panel 内容 ────────────────────────────────────
  build_scope_lines <- function() {
    # 按基因分组 mutation panel
    gene_counts <- dt[, .N, by = gene][order(-N)]
    gene_summary <- paste(sprintf("%s (%d)", gene_counts$gene, gene_counts$N),
                          collapse = " · ")
    paste(
      "───── 检测内容 / Scope ─────",
      sprintf("突变 panel (%d 个位点): %s", n_total, gene_summary),
      "融合 panel (13 个 partner 区域): Phase 2 EXPERIMENTAL — 详见第 3 页",
      "    NSCLC actionable: EML4-ALK, KIF5B/CCDC6/NCOA4-RET, CD74/SLC34A2/TPM3/EZR-ROS1,",
      "                       TFG-NTRK1, CD74-NRG1",
      "    其他: ETV6-NTRK3, TPM3-NTRK1, BCR-ABL1",
      sep = "\n")
  }

  # ── 3. Overview block ───────────────────────────────────────────────────
  build_overview_lines <- function() {
    paste(
      "───── 检测结果总览 ─────",
      sprintf("总扫描位点:                %d", n_total),
      sprintf("    检出 (DETECTED):       %d", n_detected),
      sprintf("    野生型 (Wild-type):    %d", n_wt),
      sprintf("    此平台不可测:          %d", n_invisible),
      sprintf("    覆盖深度不足:          %d", n_insufficient),
      sep = "\n")
  }

  # ── 4. Detected block — 完整临床细节 ────────────────────────────────────
  build_detected_lines <- function() {
    if (n_detected == 0) {
      return(paste(
        "───── 检出突变 ─────",
        "本次扫描未在 panel 内检出符合阈值的 driver mutation。",
        sep = "\n"))
    }
    det <- dt[call_code == "DETECTED"]
    lines <- "───── 检出突变 ─────"
    for (i in seq_len(nrow(det))) {
      r <- det[i]
      n_info <- lookup_note(r$gene, r$name)
      lines <- c(lines, sprintf("● %s %s    (%s:%d %s>%s)",
                                 r$gene, r$name, r$chrom, r$pos, r$ref, r$alt))
      if (is_pool && "n_samples_pooled" %in% names(r)) {
        lines <- c(lines, sprintf("   合并样本: %d 个;  ALT %d / 总碱基 %d  →  MAF %.1f%%   (P = %s)",
                                   r$n_samples_pooled, r$n_alt, r$n_base,
                                   r$maf * 100, fmt_pval(r$p_value)))
      } else {
        lines <- c(lines, sprintf("   ALT %d / 总碱基 %d  →  MAF %.1f%%   (P = %s, Q30+ALT = %d)",
                                   r$n_alt, r$n_base, r$maf * 100,
                                   fmt_pval(r$p_value), r$n_alt_q30))
      }
      lines <- c(lines, sprintf("   临床类别: %s", n_info$class))
      lines <- c(lines, sprintf("   背景: %s", n_info$note))
    }
    paste(lines, collapse = "\n")
  }

  # ── 5. Non-detected breakdown — 按 (基因 × 结论) 分组 ──────────────────
  build_other_lines <- function() {
    if (n_total - n_detected == 0) return("")
    sections <- character()
    add <- function(text) sections <<- c(sections, text)

    fmt_gene_list <- function(rows, indent = "    ", line_width = 95) {
      # 按基因聚合，再折行为多 lines（fontsize 9 + 11 inch page ≈ 95 char / line）
      g <- rows[, .(vars = paste(name, collapse = ", ")), by = gene][order(gene)]
      one_line <- paste(sprintf("%s: %s", g$gene, g$vars), collapse = " ; ")
      wrapped <- strwrap(one_line, width = line_width, exdent = nchar(indent),
                          initial = indent)
      paste(wrapped, collapse = "\n")
    }

    add("───── 未检出但已扫描的位点 ─────")

    wt <- dt[call_code == "WILD_TYPE"]
    if (nrow(wt) > 0) {
      add(sprintf("\n● 野生型 / Wild-type (%d 个)：", nrow(wt)))
      add(fmt_gene_list(wt))
    }

    inv <- dt[call_code == "POSITION_INVISIBLE"]
    if (nrow(inv) > 0) {
      add(sprintf("\n● 此平台不可测 (%d 个)  — 在当前测序化学下被 N-CIGAR 跨越 (intron skip)：", nrow(inv)))
      add(fmt_gene_list(inv))
      add("    [建议在 microwell / xingeyuan 平台重测以获得完整覆盖]")
    }

    ins <- dt[call_code == "INSUFFICIENT_COV"]
    if (nrow(ins) > 0) {
      add(sprintf("\n● 覆盖深度不足 (%d 个) — 总 base reads < 5：", nrow(ins)))
      add(fmt_gene_list(ins))
    }

    paste(sections, collapse = "\n")
  }

  # ── 6. Recommendation ───────────────────────────────────────────────────
  build_rec_lines <- function() {
    paste(
      "───── 解读建议 ─────",
      "以上结果为算法层 detector 输出，未经临床医师审阅。",
      "建议将原始 BAM、突变 call、患者临床信息一并提交至",
      "分子肿瘤委员会 (MDT) 进行综合判断。",
      sep = "\n")
  }

  # ── Compose & render ────────────────────────────────────────────────────
  # 三段 body：scope+overview / detected+others / recommendation
  # 用空行隔开，单 textGrob 输出
  body_text <- paste(
    build_meta_lines(),
    "",
    build_scope_lines(),
    "",
    build_overview_lines(),
    "",
    build_detected_lines(),
    "",
    build_other_lines(),
    "",
    build_rec_lines(),
    sep = "\n"
  )

  grid.newpage()

  # Title
  grid.text(
    if (is_pool) "临床突变 Panel — 患者级合并报告"
    else        "临床突变 Panel — 样本级报告",
    x = 0.5, y = 0.965,
    gp = gpar(fontfamily = base_family, fontface = "bold", fontsize = 16, col = "navy"))

  # Subtitle (sample / patient id)
  grid.text(title,
            x = 0.5, y = 0.925,
            gp = gpar(fontfamily = base_family, fontsize = 13, col = "darkblue"))

  # Body (single block; size sufficient for 1 detected variant + grouped lists)
  grid.draw(textGrob(body_text,
                     x = 0.04, y = 0.89,
                     just = c("left", "top"),
                     gp = gpar(fontfamily = base_family, fontsize = 9, lineheight = 1.18)))

  # RUO banner at bottom
  pushViewport(viewport(y = 0.025, height = 0.04))
  grid.draw(make_ruo_banner(base_family))
  popViewport()
}
