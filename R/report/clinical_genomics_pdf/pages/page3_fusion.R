# =============================================================================
# R/report/clinical_genomics_pdf/pages/page3_fusion.R — Page 3: Fusion panel
# =============================================================================
# Phase 2 (EXPERIMENTAL): 列出 fusion panel 内容 + 检出 / 未检出明细。
# 与 mutation page 1 结构对齐：scope + overview + detected + 未检出明细 + 建议。
#
# 因 validation N=1，所有检出 + 未检出 fusion 都明确标注 EXPERIMENTAL caveat。
# =============================================================================

render_cg_page3_fusion <- function(fusion_dt, title, is_pool, base_family) {
  # fusion_dt 可能为 NULL（mutation-only report — phase 2 disabled / no chimeric）
  if (is.null(fusion_dt) || nrow(fusion_dt) == 0) {
    grid.newpage()
    grid.text("融合 / Fusion 检测",
              x = 0.5, y = 0.95,
              gp = gpar(fontfamily = base_family, fontface = "bold",
                        fontsize = 16, col = "navy"))
    grid.draw(textGrob(paste(
      "本次报告未运行 fusion 检测。",
      "",
      "新样本运行 fusion 扫描的方法：",
      "  bash scripts/ops/run_chimeric_per_sample.sh <SID>",
      "然后 re-run clinical genomics orchestrator。",
      "",
      "详见 docs/gen_bam.md §9b。",
      sep = "\n"),
      x = 0.05, y = 0.85,
      just = c("left", "top"),
      gp = gpar(fontfamily = base_family, fontsize = 11)))
    pushViewport(viewport(y = 0.025, height = 0.04))
    grid.draw(make_ruo_banner(base_family))
    popViewport()
    return(invisible(NULL))
  }

  # ── 统计 ─────────────────────────────────────────────────────────────
  n_total       <- nrow(fusion_dt)
  n_detected    <- sum(fusion_dt$call_code == "DETECTED")
  n_blacklisted <- sum(fusion_dt$in_blacklist == 1L)
  n_lowcomplex  <- sum(fusion_dt$low_complexity == 1L)
  n_reads_pos   <- sum(fusion_dt$n_reads > 0)
  data_present  <- isTRUE(all(fusion_dt$chimeric_data_present))

  # ── Scope block ──────────────────────────────────────────────────────
  build_scope <- function() {
    paste(
      "───── Fusion panel 检测内容 / Scope ─────",
      sprintf("Fusion panel: %d 个 partner 区域对", n_total),
      "  NSCLC actionable: EML4-ALK · KIF5B/CCDC6/NCOA4-RET · CD74/SLC34A2/TPM3/EZR-ROS1",
      "                    TFG-NTRK1 · CD74-NRG1",
      "  其他: ETV6-NTRK3 · TPM3-NTRK1 · BCR-ABL1",
      "",
      "检测方法: STAR plain alignment (R2 only, --chimOutType Junctions)",
      "  + ≥3 reads/10bp 单 bp 聚集阈值",
      "  + Healthy-WBC blacklist 过滤（来自 43 个 healthy/spike 样本）",
      "  + 低复杂度过滤（polyA/polyT/repeat 邻位）",
      sep = "\n")
  }

  # ── Experimental caveat ────────────────────────────────────────────
  caveat_text <- paste(
    "⚠ EXPERIMENTAL — Fusion caller validation N=1",
    "目前 cohort 内仅 1 个 confirmed real fusion（CTC-20260101-1 CD74-ROS1, 12 reads）",
    "尚未满足 §0.1 戒律 ≥3 cross-platform 验证要求。检出结果仅作筛查参考，",
    "需 orthogonal 方法（如 RT-PCR / FISH / DNA panel）正交验证后方可临床使用。",
    sep = "\n")

  # ── Overview block ──────────────────────────────────────────────────
  build_overview <- function() {
    if (!data_present) {
      return(paste(
        "───── Fusion 检测状态 ─────",
        "本样本 chimeric junction 数据缺失。",
        "运行 `bash scripts/ops/run_chimeric_per_sample.sh <SID>` 后 re-run.",
        sep = "\n"))
    }
    paste(
      "───── 检测结果总览 ─────",
      sprintf("Fusion panel 位点:            %d", n_total),
      sprintf("    有 chimeric reads 候选:   %d", n_reads_pos),
      sprintf("    被 healthy-WBC 黑名单滤掉: %d", n_blacklisted),
      sprintf("    被低复杂度滤掉:           %d", n_lowcomplex),
      sprintf("    DETECTED (passes filter): %d", n_detected),
      sep = "\n")
  }

  # ── Detected block ──────────────────────────────────────────────────
  build_detected <- function() {
    if (n_detected == 0) {
      if (data_present) {
        return("───── 检出融合 ─────\n未检出符合阈值的 actionable fusion。")
      } else {
        return("")  # NOT_AVAILABLE — already handled in overview
      }
    }
    det <- fusion_dt[call_code == "DETECTED"]
    lines <- "───── 检出融合 ─────"
    for (i in seq_len(nrow(det))) {
      r <- det[i]
      lines <- c(lines, sprintf("● %s  (%s)", r$fusion_name, r$indication))
      lines <- c(lines, sprintf("   断点: %s", r$top_breakpoint))
      # Show molecule count alongside raw reads when UMI dedup ran (n_molecules
      # set + not NA). Without dedup the parenthetical is suppressed so legacy
      # / no-BAM runs render identically to before.
      reads_line <- if ("n_molecules" %in% names(r) && !is.na(r$n_molecules)) {
        sprintf("   Reads at top 10bp bin: %d  (UMI-deduped molecules: %d)",
                r$n_reads, r$n_molecules)
      } else {
        sprintf("   Reads at top 10bp bin: %d", r$n_reads)
      }
      lines <- c(lines, reads_line)
      lines <- c(lines, sprintf("   状态: %s", r$call_display))
      # Per-cell stats: three states — succeeded (n_fusion_cells > 0), succeeded
      # but no cells found (n_fusion_cells == 0, per_cell_csv non-sentinel), and
      # unavailable (per_cell_csv == "[FAILED]" or "[BAM_MISSING]").
      pc_sentinel <- if ("per_cell_csv" %in% names(r)) r$per_cell_csv else ""
      if (isTRUE(pc_sentinel %in% c("[FAILED]", "[BAM_MISSING]"))) {
        reason <- if (pc_sentinel == "[BAM_MISSING]") "STARsolo BAM 缺失" else "samtools/helper 失败"
        lines <- c(lines, sprintf("   Per-cell 分析: 不可用 (%s) — 见运行日志", reason))
      } else {
        has_per_cell <- "n_fusion_cells" %in% names(r) &&
                         !is.na(r$n_fusion_cells) && r$n_fusion_cells > 0
        if (has_per_cell) {
          nfc <- r$n_fusion_cells
          ncc <- r$n_confcnv_with_fusion
          nct <- r$n_confcnv_total
          no  <- r$n_malig_other_with_fusion
          nout <- r$n_outside_with_fusion
          # Specificity denominator: ConfCNV + other rare-cell candidates.
          # Note: "malig_other" pools any barcode in _final_malignant_barcodes.csv
          # that is not Confident_CNV — including explicit No_CNV_Evidence cells.
          # Specificity is therefore "fusion+ falls in candidate rare-cell list",
          # NOT "fusion+ falls in confirmed-malignant cells".
          in_candidate <- ncc + no
          spec_pct <- if (nfc > 0) in_candidate / nfc * 100 else 0
          confcnv_frac <- if (!is.na(nct) && nct > 0) sprintf("%d/%d = %.2f%%", ncc, nct, ncc/nct*100)
                          else sprintf("%d (ConfCNV cohort 缺失)", ncc)
          lines <- c(lines, "   Per-cell 分析 (cross-ref STARsolo BAM + 稀有细胞候选层):")
          lines <- c(lines, sprintf("     Fusion+ cells (≥1 chimeric read): %d", nfc))
          lines <- c(lines, sprintf("     · 高置信肿瘤 (ConfCNV): %s [LOWER BOUND]", confcnv_frac))
          lines <- c(lines, sprintf("     · 候选稀有细胞层 (非 ConfCNV, 含 No_CNV_Evidence): %d", no))
          lines <- c(lines, sprintf("     · 背景 (不在候选层): %d", nout))
          lines <- c(lines, sprintf("     Specificity (fusion+ 落在候选层): %.0f%%", spec_pct))
          lines <- c(lines, "     ⚠ 3' 化学 sensitivity ~5%, 实际 fusion+ tumor 比例可能为 lower bound 的 5-30 倍")
        }
      }
      lines <- c(lines, "   ⚠ Phase 2 EXPERIMENTAL — 需 orthogonal 验证 (RT-PCR/FISH/DNA panel)")
    }
    paste(lines, collapse = "\n")
  }

  # ── Per-status panel breakdown ─────────────────────────────────────
  build_other <- function() {
    if (!data_present) return("")
    sections <- character()
    add <- function(t) sections <<- c(sections, t)

    add("───── 未检出 fusion 明细 ─────")

    nd <- fusion_dt[call_code == "NOT_DETECTED" & n_reads == 0]
    if (nrow(nd) > 0) {
      add(sprintf("\n● 无 chimeric reads (%d):", nrow(nd)))
      add(paste0("    ", paste(nd$fusion_name, collapse = " · ")))
    }

    bl <- fusion_dt[in_blacklist == 1L]
    if (nrow(bl) > 0) {
      add(sprintf("\n● 被 healthy 黑名单滤掉 (%d) — 该 bp 在健康对照中也常出现 (artifact):",
                  nrow(bl)))
      add(paste0("    ", paste(bl$fusion_name, collapse = " · ")))
    }

    lc <- fusion_dt[low_complexity == 1L & in_blacklist == 0L]
    if (nrow(lc) > 0) {
      add(sprintf("\n● 低复杂度断点滤掉 (%d) — bp 附近含 polyA/polyT/repeat:",
                  nrow(lc)))
      add(paste0("    ", paste(lc$fusion_name, collapse = " · ")))
    }

    low_reads <- fusion_dt[n_reads > 0 & n_reads < 3 & in_blacklist == 0L & low_complexity == 0L]
    if (nrow(low_reads) > 0) {
      add(sprintf("\n● Reads 数低于阈值 (%d) — <3 reads 单 bp 聚集:",
                  nrow(low_reads)))
      add(paste0("    ", paste(low_reads$fusion_name, collapse = " · ")))
    }

    paste(sections, collapse = "\n")
  }

  # ── Render ──────────────────────────────────────────────────────────
  body_text <- paste(
    build_scope(),
    "",
    caveat_text,
    "",
    build_overview(),
    "",
    build_detected(),
    "",
    build_other(),
    sep = "\n")

  grid.newpage()
  grid.text("融合 Panel — 检测内容与结果",
            x = 0.5, y = 0.965,
            gp = gpar(fontfamily = base_family, fontface = "bold",
                      fontsize = 16, col = "navy"))
  grid.text(title,
            x = 0.5, y = 0.925,
            gp = gpar(fontfamily = base_family, fontsize = 13, col = "darkblue"))
  grid.draw(textGrob(body_text,
                     x = 0.04, y = 0.89,
                     just = c("left", "top"),
                     gp = gpar(fontfamily = base_family, fontsize = 9, lineheight = 1.18)))
  pushViewport(viewport(y = 0.025, height = 0.04))
  grid.draw(make_ruo_banner(base_family))
  popViewport()
}
