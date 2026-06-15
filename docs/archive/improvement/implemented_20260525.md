# 已实现改进归档 — 2026-05-25

本文整理 2026-05-19 至 2026-05-25 期间已经进入代码、配置、运行脚本、当前策略合同，或已经形成稳定结论的改进项。对应原始设计文档已经移动到 `docs/archive/improvement/implemented/`；本文件作为归档索引。

## 状态口径

- `已落地`：代码 / 配置 / ops 脚本已经存在，并有相应测试、golden harness 或 benchmark/验收脚本。
- `部分落地`：核心结构已经进入代码，但仍有未完成阶段或未跑完 release 级验收。
- `吸收到当前合同`：源文档的设计已经并入 `docs/rare_cell_strategy_*.md`、`docs/pan_leuko_strategy_v5.md` 或 `docs/lessons_learned.md`。

## 已落地或部分落地条目

| 改进项 | 来源文档 | 实现位置 | 实现时间 | 效果与验收状态 |
|---|---|---|---|---|
| 恶性检测器注册表、`cell_evidence_long`、CNV fusion 层 | `docs/archive/improvement/implemented/malignancy_detector_refactor_design_opencode_v1_20260521.md`; `docs/rare_cell_strategy_v15.md` | `R/detectors/*`; `R/06_infercnv_scoring.R`; `R/report/load.R`; `tests/golden/verify_fusion_cnv.R`; `tests/golden/verify_writeback.R` | 2026-05-22 至 2026-05-24 | `infercnv` / `scevan` / `numbat` 已统一成检测器长表；R/06 非致命写出 `<sid>_cell_evidence_long.csv`；R/08/R/report 可从长表 writeback。目标是分类中性，golden harness 已建立。 |
| R/08 报告与分类结构拆分 | `docs/archive/improvement/implemented/malignancy_detector_refactor_design_opencode_v1_20260521.md`; `docs/archive/improvement/implemented/report_output_simplification_plan_20260517.md` | `R/report/load.R`; `R/report/classify/*`; `R/report/pdf/*`; `R/08_clinical_report.R`; `tests/golden/README.md` | 2026-05-22 至 2026-05-24 | PDF helpers、pseudobulk、hallmarks、部分 gates 已拆出；R/08 仍非完全薄编排层，`run_v12_classification()` 仍保留大量局部变量和 `list2env()` 注入，因此 Step 5 仍是部分落地。 |
| Golden classification regression net | `docs/archive/improvement/implemented/malignancy_detector_refactor_design_opencode_v1_20260521.md` Step 0b | `tests/golden/golden.R`; `tests/golden/baselines/*`; `tests/golden/README.md` | 2026-05-22 后 | 六样本 per-cell CSV 指纹已经版本化，用于验证 detector / fusion / report refactor 的逐字节一致性。当前尚未覆盖所有中间连续分数，后续见 TODO。 |
| `ClassificationState` 冻结 list 构造器 | `docs/rare_cell_strategy_v15.md`; `docs/archive/improvement/implemented/malignancy_detector_refactor_design_opencode_v1_20260521.md` | `R/classification_state.R`; `tests/golden/verify_classification_state.R`; `R/report/classify/engine.R` | 2026-05-22 后 | 构造器与 environment 禁用检查已落地；门控函数尚未全部改为只消费 `cs` 的纯函数，仍属于部分落地。 |
| WBC similarity shadow detector | `docs/rare_cell_strategy_v15.md`; `docs/archive/improvement/implemented/malignancy_detector_refactor_design_opencode_v1_20260521.md` | `python/03b_wbc_similarity.py`; `python/00_main.py`; `R/detectors/detector_wbc_similarity.R`; `R/detectors/fusion_anti.R`; `configs/run_config.yaml::malignancy_detectors.wbc_similarity` | 2026-05-22 至 2026-05-24 | 结构已接入 Phase 0 和 R detector registry；`weight: 0.0`，只写 shadow 反证列，不改变 `Final_Subtype`。仍需确认生产 reference 目录、训练 manifest 与校准结果。 |
| STARsolo Velocyto 基础设施与 splice detector 读取层 | `docs/archive/improvement/sunset/claude_detector_splice_ambient_design_20260521.md`; `docs/archive/improvement/sunset/4b1_velocyto_uf_per_platform_20260524.md` | `scripts/ops/run_4b0_velocyto.sh`; `scripts/ops/check_4b0_velocyto.sh`; `R/detectors/detector_splice.R`; `tests/golden/verify_detector_splice.R`; `configs/splice_calibration/*.yaml` | 2026-05-21 至 2026-05-24 | Velocyto 后端验证、读取层与校准脚本已存在；但 panel-uf 作为分类反证已经 SUNSET，`configs/run_config.yaml::splice_ambient.enabled=false` 永久保持。基础设施保留给 RNA velocity 或未来独立 IR/burst 分析。 |
| Pooled WBC reference 默认化 | `docs/rare_cell_strategy_v15.md` CNV evidence / pooled reference sections; `docs/archive/improvement/implemented/numbat_reference_probe_20260519.md`; `docs/improvement/todo/numbat_reference_hca_harmony_stratified_ref_20260520.md` | `R/10_build_pooled_wbc_ref.R`; `R/05_run_infercnv.R`; `R/06_infercnv_scoring.R`; `configs/run_config.yaml::thresholds.infercnv.pooled_wbc_ref_path`; `configs/run_config.yaml::thresholds.numbat.lambdas_ref_path`; `scripts/ops/run_build_pooled_wbc_ref.sh` | 2026-05-10 至 2026-05-20 | InferCNV replace 模式与 Numbat `lambdas_ref_path` 优先级已落地。是否采用 v1/v3/HCA-stratified 具体版本仍需按 probe 结果最终定版。 |
| CNV noisy-gene mask 与 Expression-only 隔离 | `docs/rare_cell_strategy_v15.md` CNV noisy-gene mask / Expression-only sections; `docs/archive/improvement/implemented/chr19_systematic_cnv_false_positive.md`; `docs/archive/improvement/implemented/chr19_cnv_false_positive_optimized_recommendation.md` | `R/cnv_gene_mask.R`; `R/05_run_infercnv.R`; `R/06_infercnv_scoring.R`; `R/10_build_pooled_wbc_ref.R`; `R/classification_state.R`; `configs/run_config.yaml::thresholds.cnv_evidence.allow_expr_only_concordant_strong_labels` | 2026-05-18 后 | IG/TR/HLA/S100A/RP/MT noisy genes 统一屏蔽；`Expression_Only_CNV` 默认不再进入 classic strong label，只保留可见候选池与审计。 |
| 炎症性单核 IFN/innate CNV artifact 重分类 | `docs/rare_cell_strategy_v15.md`; `docs/improvement/todo/pan_leuko_v5_known_caveats.md` | `R/08_clinical_report.R`; `R/report/classify/vetoes.R`; `R/09_pan_leuko.R`; `configs/benchmark_panel.yaml` | 2026-05-16 后 | `Inflammatory Monocyte / IFN+ (Non-CTC)` 与 innate 相关输出已接入 rare-cell 与 pan-leuko 报告，目标是把炎症驱动的表达 CNV 伪信号从 CTC 计数中拆出。 |
| Pan-leuko v5 Phase 1-3 | `docs/pan_leuko_strategy_v5.md`; `docs/archive/improvement/implemented/pan_leuko_v5_full_classification_overhaul.md`; `docs/archive/improvement/implemented/RM2604142_pan_leuko_unresolved_wbc.md` | `R/02_lineage_scoring.R`; `R/09_pan_leuko.R`; `R/08_clinical_report.R`; `configs/pan_leuko_v5_phase1_benchmark.yaml`; `configs/pan_leuko_v5_full_rm_acceptance.yaml`; `scripts/ops/run_pan_leuko_v5_*` | 2026-05-13 至 2026-05-24 | 13 个 UCell lineage axes、neutrophil-first、strict/expanded、CBC 五分类、Immune_Response_Tier、Treatment_Risk_Flags 与 audit 字段已落地。Phase 4 的 R/03 reference 同步已由实证记录转入 SUNSET；默认关闭，未来只在 pooled reference rebuild 项目中重评。 |
| Pseudobulk / report 页面扩展 | `docs/archive/improvement/implemented/pseudobulk_diagnostic_review_plan_20260505.md`; `docs/archive/improvement/implemented/pseudobulk_diagnostic_review_plan_v2.md`; `docs/archive/improvement/implemented/report_output_simplification_plan_20260517.md` | `R/report/pseudobulk.R`; `R/report/pdf/pages/page7c_pseudobulk.R`; `R/report/pdf/pages/*`; `R/report/pdf/build.R` | 2026-05-17 至 2026-05-24 | Pseudobulk 诊断与多页 PDF 拆分已接入。报告类 refactor 以后必须补 PDF 页数/大小检查，不能只依赖 CSV golden。 |
| Pipeline pileup parallelization | `docs/archive/improvement/implemented/pileup_parallel_plan_20260510.md` | `run_samples.sh`; `.agents/skills/dld-pipeline-runner/SKILL.md`; `scripts/ops/run_pipeline_0509_oss_extra.sh`; `scripts/ops/run_pipeline_0512_extra2.sh` | 2026-05-10 后 | `run_samples.sh` 已支持 `--max-pileup-parallel N`，默认 1 保持兼容；大批量样本可并发 cellsnp-lite pileup，技能文档也已更新。 |
| 早期 code review 修复批次 | `docs/archive/improvement/implemented/code_review_20260502.md`; `docs/archive/improvement/implemented/code_review_20260503.md`; `docs/archive/improvement/implemented/code_review_followup_20260503.md`; `docs/archive/improvement/implemented/code_review_new_findings_20260503.md`; `docs/archive/improvement/implemented/scope_review_20260504.md` | `R/*`; `python/*`; `scripts/*`; `run_samples.sh`; `scripts/ops/lib.sh`; `configs/*` | 2026-05-02 至 2026-05-04 | 文档中大量条目已标注 `✅ 已完成`，并可在当前代码中看到对应防御性检查、缓存、绝对解释器路径、logger/handler 清理、checkpoint/ops 改进。剩余结构性问题已被 V15 refactor 接管。 |

## 需要继续追踪的“部分落地”

1. **V15 Step 5 纯函数门控化**：已有 `R/report/classify/gates/*` 和 `ClassificationState`，但 `run_v12_classification()` 尚未完全改为 `gate_xxx(cs)` 纯函数流水线。
2. **WBC similarity 的生产校准**：结构已接入，仍需确认 `.wbc_similarity_ref/latest`、31 样本训练集、score 方向和健康/spike-in sanity summary。
3. **Pan-leuko v5 R/03 Phase 4**：该方向已由 2026-05-16 实证记录转入 SUNSET；若未来重评，应作为 pooled reference rebuild 项目，而不是当前 V5 默认上线项。
4. **报告 PDF 验收**：`tests/golden` 保护分类 CSV，不保护 PDF 页数/渲染完整性；`docs/lessons_learned.md` 已要求报告类 refactor 必须检查 PDF 页数。


## 物理归档清单

Completed / absorbed notes now live under `docs/archive/improvement/implemented/`.
The directory includes code-review fixes, CNV artifact handling, detector registry
refactor notes, Numbat/InferCNV diagnostic probes, Option B.6, pan-leuko V5
Phase 1-3 design notes, pseudobulk/report refactors, pileup parallelization, and scope-review notes.
