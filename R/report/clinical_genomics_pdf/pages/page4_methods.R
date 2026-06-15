# =============================================================================
# R/report/clinical_genomics_pdf/pages/page4_methods.R — Page 4: 方法 & 局限
# =============================================================================
# 镜像 R/report/pdf/pages/ 各 page 的简单 textGrob 用法。
# 此页提供方法论 + 阈值 + 已知局限 + 引用。文本静态，未来如果阈值变动需要同步更新。
# =============================================================================

CG_METHODS_TEXT <- "
方法 / Methods

突变检测 (Mutation panel - Phase 1, production)
  数据来源: STARsolo Aligned.sortedByCoord.out.bam (含 CB/UB tag)。
  对每个 panel 位点用 samtools view 拉出 reads, 按 CIGAR walk 解析 ref-position
  上的具体碱基; 按碱基统计 REF / ALT / indel / intron-skip。

  阈值 (保守策略 - 优先低假阳性):
    · 总 base reads ≥ 5
    · 可见度 ≥ 30% (base reads / 总深度, lessons §0.8)
    · ALT reads (Phred ≥ 30) ≥ 3
    · MAF > 5%
    · P 值 < 1e-3 (Poisson, 错误率 1% 基线)

位点可见度 (Position Visibility)
  3' 化学 (droplet / dapu) 在许多中间 exon 上无法可靠测试 — reads 用 N-CIGAR
  (intron skip) 跨越该位点而非比对到具体碱基。这类位点标记为“此平台不可测”;
  建议在 microwell / xingeyuan 化学平台上重测以获得完整 panel 覆盖。

患者级合并 (Patient pool, 仅当 ≥2 样本时启用)
  跨样本 reads 在每个位点上合并; 可见度门: 仅当样本自身可见度 ≥ 30% 时, 该样本
  的 reads 才计入合并 pool (避免不可测平台的 N-CIGAR 污染信号)。

融合检测 (Fusion panel - Phase 2 EXPERIMENTAL)
  数据来源: STAR plain alignment (R2 only, --chimOutType Junctions). 由
  scripts/ops/run_chimeric_per_sample.sh 在 STARsolo 之后单独运行 (STAR 2.7.11b
  在 STARsolo + chimOut 任何组合下都 segfault, 必须分两步, docs/gen_bam.md §9b)。
  Chimeric.out.junction 输出到 /path/to/scRNA-results/_chimeric_audit/<SID>/。

  Fusion 阈值与过滤:
    · ≥3 reads 在同一 10bp 断点 bin 内聚集
    · Healthy-WBC 黑名单过滤 (configs/clinical_panels/
      healthy_wbc_fusion_blacklist.tsv): 任何在 ≥1 个 healthy 样本里达到
      ≥3 reads/10bp 的断点 bin 都被标为 artifact 自动剔除 (lessons §0.11)
    · 低复杂度过滤: 断点 ±20bp 含 homopolymer >= 8bp (polyA/polyT/repeat) → 剔除

  Validation 状态: N=1 (CTC-20260101-1 droplet, CD74-ROS1 12 reads 单 bp)。
  尚未满足 §0.1 戒律 ≥3 cross-platform 验证要求, 因此所有 fusion 检出标注
  EXPERIMENTAL caveat — 需 orthogonal 方法 (RT-PCR / FISH / DNA panel) 验证。

已知局限
  · Indel calling (如 EGFR exon 19 del) 当前仅按锚点位置近似, 尚不支持全长检测。
  · Fusion 检测 N=1 验证, 仅作筛查信号; 不可作临床诊断决策依据。
  · 本 panel 仅覆盖 38 个 hot-spot mutations + 13 个 fusion partner 区域;
    完整临床 NGS 信息需依赖独立 panel sequencing。
  · 参考基因组: GRCh38-2020-A (10x Genomics)。

引用
  · Panel:     configs/clinical_panels/pan_cancer_panel.yaml
  · Blacklist: configs/clinical_panels/healthy_wbc_fusion_blacklist.tsv
  · Lessons:   docs/lessons_learned.md §0.6-§0.8 (位点可见度), §0.11 (fusion 黑名单),
                                       §5.7 (spike-in 验证)
  · Module:    R/13_clinical_genomics/ + R/report/clinical_genomics_pdf/
"

render_cg_page4_methods <- function(base_family) {
  grid.newpage()
  grid.text("方法 / 局限 / Methods & Limitations",
            x = 0.5, y = 0.97,
            gp = gpar(fontfamily = base_family, fontface = "bold", fontsize = 14))
  grid.draw(textGrob(CG_METHODS_TEXT,
                     gp = gpar(fontfamily = base_family, fontsize = 8.5,
                               lineheight = 1.18),
                     just = c("left", "top"), x = 0.04, y = 0.94))
  pushViewport(viewport(y = 0.02, height = 0.04))
  grid.draw(make_ruo_banner(base_family))
  popViewport()
}
