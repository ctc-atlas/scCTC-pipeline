# 中性粒细胞 N1/N2(促肿瘤 / 抑肿瘤)亚群分类 — 可行性评估

> 日期：2026-05-29
> 触发：用户希望优化 pan-leuko report,增加中性粒细胞分类,加入"促进癌症 / 抑制癌症"多个亚群(N1/N2 极化思路)。
> 性质:feasibility eval(按 `docs/lessons_learned.md` §0 戒律 + memory 要求,动手集成前先评估)。
> 关联:`docs/pan_leuko_strategy_v5.md` §10(功能 overlay)、`docs/improvement/todo/pan_leuko_v5_known_caveats.md` item K(中性粒成熟度芯片约束)、`docs/archive/improvement/DLD_activated_neutrophil_like_cells.md`。

## 结论(TL;DR)

**NO-GO**(对"把二元 N1/N2 促/抑肿瘤亚群作为主报告中性粒子型上线")。结论建立在 **marker 生物学**(下方 #1、#2)上,跨 6 样本 / 3 平台 / HD+PT 验证;**不**依赖基质论证。

> **⚠️ 撤回(2026-05-29,用户指正 + 数据复核,§0.4)**:本文初版有第三条"基质不足"理由(称 Q6 不富集中性粒、无法建基线)——**已证伪、整条作废**。真相:Q6/微孔**充分富集中性粒**(Q6 新格元患者 7865/13473 个中性粒)。"那几个 Q6 HD 只有 7–12 个中性粒"是因为它们是**达普(droplet)平台**(达普 3' 即使用 Q6 芯片也测不到中性粒),而非 Q6 芯片之过。全队列中性粒丰富样本达 **45 个**(全微孔)。基质**不是** NO-GO 的理由;详见 `neutrophil_maturation_continuum_pilot_20260529.md` §1。

1. **N1(抗肿瘤)panel 在循环中性粒里基本失效**(跨 6 样本 / 3 平台 / HD+PT 一致):配置里的 N1 基因要么死(CXCL9 不在矩阵、CXCL10/IL1A 检出≈0),要么是**单核主导**(TNF/IL1B/CCL3 在 Ref_Monocyte 远高于 Ref_Neutrophil;实测 IL1B 中性粒 8–20% vs 单核 11–69%),要么非特异(FAS)。唯一在中性粒有弱检出的 ICAM1 是黏附/激活 marker(DLD 芯片激活混淆)。且该"N1 信号"在 **HD 中性粒里也高** → 是激活/处理假象,不是抗肿瘤生物学。
2. **N2(促肿瘤)panel 实际是成熟度代理 + 真信号已被 PMN-MDSC 覆盖**:决定性的是**基因组成** —— 6 个 N2 基因里 FCGR3B+CXCR2 是中性粒身份/成熟 marker、CXCR4 非特异(T 细胞里更高)、VEGFA 在中性粒里死,**只剩 ARG1+MMP9 是真正中性粒富集的"促肿瘤"基因**(ARG1 检出:resting 0.5–2%,高 MDSC 患者 6–19%,在 ambient floor 之上,不是死基因)。而这唯一的真信号与**现有 PMN-MDSC overlay 同轴**(ARG1+MMP9 vs PMN-MDSC,rho 0.17–0.43 跨 6 样本一致为正,非循环论证)→ 增量信息接近零。

**与成熟谱的关系**:用户随后转向"成熟谱"分析(第三条轴,≠ 促/抑肿瘤),见 `neutrophil_maturation_continuum_pilot_20260529.md`。

**正向建议**:循环血里"促肿瘤中性粒"的成熟、被验证的对应物就是 **PMN-MDSC / 低密度中性粒(LDN)**,项目**已经有**(`MDSC_Total_Burden_Pct`,在 2 个 Q6 患者上分别 41.7% / 20.9% 已触发)。若要给临床一个显式的"促肿瘤中性粒"读出,正确做法是**复用 / 更名既有 PMN-MDSC 负担**(可把 ARG1+MMP9 作为支持 marker,且按 Q6 芯片门控、仅 audit),而**不是**新建二元 N1/N2 轴;**不应**加 N1 抗肿瘤轴(无循环证据 + 激活假象 + HD 假阳)。

---

## 1. 现状:N1/N2 panel 已存在但是死配置

`configs/run_config.yaml` 的 `report_phenotypes:` 段里**已定义** N1/N2 panel:

```yaml
n1_neutrophil:  [TNF, IL1A, IL1B, CCL3, CXCL9, CXCL10, ICAM1, FAS]   # 抗肿瘤
n2_neutrophil:  [ARG1, MMP9, VEGFA, CXCR2, CXCR4, FCGR3B]            # 促肿瘤
```

**消费情况(已核实,非仅字符串 grep)**:`config$report_phenotypes` 整段只在 `R/report/classify/engine.R:88` 被读进局部变量 `cfg_report`,而 `cfg_report` **此后再未被使用**(全文件仅此一处)——是死赋值;`report_phenotypes` 段**不是被 `names()`/`lapply` 遍历消费**的(那会让按名 grep 漏掉)。叠加全仓库(R/Python/scripts)对 `n1_neutrophil`/`n2_neutrophil` 按名 grep 零命中 → 确认这两个 panel **当前完全未接线**。它们读起来像是从小鼠肿瘤组织 N1/N2 文献直接抄来、未针对人外周血 3' scRNA 适配。本评估即检验"接线进 pan-leuko 是否站得住"。

## 2. 文献框架:循环 ≠ 组织

- **N1/N2 是肿瘤浸润(TAN)概念**(Fridlender 2009,小鼠,TGF-β 极化)。原始工作里**血液中性粒比例无变化**,极化是肿瘤组织内招募/定位现象,**非系统性血液信号**。把组织极化框架搬到循环血缺乏出处。
- **二元 N1/N2 现已被视为过度简化**(2023–2024 综述):领域转向状态连续谱 / 多亚簇。把过时的二元框架烤进报告不可取。
- **循环血权威框架是成熟连续谱**(Montaldo 2022, PMC9712146,即 item K 引用的同一篇,Nh0–Nh6),不是 N1/N2 极化。
- **循环血"促肿瘤"的对应物 = PMN-MDSC / LDN**(ARG1 是其免疫抑制 marker);"ISG+ 免疫刺激"亚群 ≈ 项目的 `Type_I_IFN_Response`。**两者项目都已有 overlay。**

## 3. 数据基质检查(全队列)

芯片分布(来自 93 个 `*_Immune_State_Summary_v5.csv`):

| Chip_Type | n | cohort |
|---|---:|---|
| Q6(中性粒状态唯一有效)| **9** | 7 HD + 2 PT |
| Q115 | 37 | 30 HD + 7 PT |
| Unknown(达普/ficol)| 9 | 9 HD |
| NA(芯片未解析,保守按非 Q6)| 38 | 38 PT |

**矛盾**:Q6 对中性粒状态有效但**不富集**中性粒(HD Q6 中性粒占比 2.9–6.6%)→ Q6 HD 每样本只有 7–12 个中性粒;能富集中性粒的 Q115/达普又让状态判读失效(大细胞分选偏向更大的未成熟细胞,item K)。只有 2 个 Q6 患者(RM260414-4 / RM260424-2,中性粒 7865 / 13473)基质充足。

## 4. 逐基因检出率(Q6 患者样本,Ref_Neutrophil vs ambient 对照)

每基因:检出率(raw count ≥1 的细胞%);ambient 对照取 Ref_T_Cell / Ref_Monocyte(§0.2)。

**RM260414-4(Ref_Neutrophil n=7865 | Ref_T n=2076 | Ref_Mono n=2800):**

| 基因 | 池 | Neu det% | T det% | Mono det% | 判读 |
|---|---|---:|---:|---:|---|
| ARG1 | N2 | **18.7** | 0.7 | 1.8 | 中性粒富集(~10–25× floor),真信号但弱 |
| MMP9 | N2 | 44.5 | 2.3 | 8.9 | 中性粒富集,真信号 |
| FCGR3B | N2 | 94.9 | 0.5 | 0.0 | **中性粒身份 marker**(非极化)|
| CXCR2 | N2 | 49.4 | 1.3 | 9.2 | **身份/成熟 marker** |
| CXCR4 | N2 | 34.8 | **74.4** | 48.8 | 非特异(T 更高)|
| VEGFA | N2 | 1.0 | 0.1 | 8.5 | **中性粒里死**(单核里才有)|
| TNF | N1 | 1.7 | 2.9 | 21.0 | **单核主导** |
| IL1B | N1 | 8.8 | 6.9 | **86.0** | **单核主导**(Mono mean 11.0)|
| CCL3 | N1 | 4.7 | 6.3 | 66.3 | **单核主导** |
| ICAM1 | N1 | 12.7 | 1.2 | 40.3 | 弱检出,但激活/黏附(DLD 混淆)|
| FAS | N1 | 5.9 | 10.5 | 9.0 | 非特异 |
| CXCL10 | N1 | 0.1 | 0.1 | 0.5 | **死** |
| IL1A | N1 | 0.1 | 0.0 | 3.4 | **死** |
| CXCL9 | N1 | — 不在矩阵 — | | | **死** |

RM260424-2(n=13473)趋势一致:ARG1 6.0%、MMP9 18.3%、FCGR3B 99.5%、CXCR2 80.1%、VEGFA 1.3%;N1 全弱(TNF 0.2% / IL1B 3.8% / CCL3 0.6%)。CXCL9 / IL1A 同样不在矩阵。

**Q6 HD 样本(WBC-20251124-1 / WBC-20251203-1)各只有 12 / 7 个中性粒** → 无法建基线;且这 12 个 HD 中性粒里 ICAM1/IL1B/CCL3/TNF("N1")同样高 → N1 = 激活假象在 HD 也假阳。

## 5. 细胞级冗余检查(Q6 患者中性粒内,Spearman rho)

| 比较 | RM260414-4 | RM260424-2 | 含义 |
|---|---:|---:|---|
| **N2 真抑制成分(ARG1+MMP9)vs 现有 PMN-MDSC** | **0.431** | **0.300** | 非循环论证:唯一真信号与既有 PMN-MDSC **同轴、部分重叠** |
| N1(可检出基因)vs 激活/IFN 混淆 | 0.259 | 0.053 | 中性粒内连贯性弱 → 基本噪声 |
| N2(按配置)vs 中性粒身份 marker | 0.476 | 0.522 | 旁证 N2 是成熟度代理;**但两组共享 FCGR3B/CXCR2,有构造性相关,勿当主证据** |
| N2(按配置)vs PMN-MDSC | 0.223 | 0.087 | 低,因被身份 marker 稀释 |

> 主证据是**基因组成**(§4)与 ARG1+MMP9 vs PMN-MDSC 这条非循环相关,不是 N2-vs-身份 的 rho。

## 6. Verdict 与建议

**NO-GO:不接线二元 N1/N2 作为主报告中性粒子型。** 理由见 TL;DR(基质失败 + N1 失效 + N2 = 成熟度代理且促肿瘤成分已被 PMN-MDSC 覆盖)。这与 §5.6 meta-pattern("先问现有 stack 漏掉什么,而非新工具能加什么")一致:**项目已覆盖循环中性粒临床可读的全部轴**——成熟/左移(`Left_Shift_Index`)、抑制/促肿瘤(`MDSC_Total_Burden` / PMN-MDSC)、激活(DLD-activated)、IFN(`Type_I_IFN`)。

**若用户仍想要显式"促/抑肿瘤中性粒"读出,可走的低风险路径(audit-only):**

- **促肿瘤** = 复用既有 PMN-MDSC 负担,(可选)在 audit 字段补 ARG1+MMP9 支持分(两者确有中性粒富集检出),**按实际中性粒细胞数门控(≥N Ref_Neutrophil)**,而非 `Chip_Type==Q6`(后者有 bug 且平台才是捕获决定因素,见 maturation pilot §1)。**不新建 N2 轴**(避免身份 marker 污染)。
- **抗肿瘤** = **不加**。循环血无被验证的 N1 签名;配置里的 N1 panel 是死基因 + 单核信号 + 激活假象,且 HD 假阳。
- **删除死配置**:`run_config.yaml` 的 `n1_neutrophil`/`n2_neutrophil` 既未被消费、又会误导后人以为"N1/N2 已支持",建议清理或注释为"评估后否决,见本文档"。

## 7. 与 §0 戒律的对应

- §0.1(多样本):marker 结论跨 6 样本 / 3 平台(新格元 RM、xingeyuan、Q115)/ HD+PT 验证,稳。
- §0.2(ambient 对照):逐基因检出都带 Ref_T_Cell / Ref_Monocyte floor;N1 基因的"单核主导"正是靠对照看出来的。
- §0.4(反例推翻自己):初版"基质墙"理由被用户两次反例(Q6 能富集中性粒、平台才是关键)+ 数据复核**证伪并撤回**(见 TL;DR 警告框)。
- §0.9 精神(ROI/冗余,非字面 AUC 门——这是 ecology 报告非恶性 detector):N2 的促肿瘤成分冗余于 PMN-MDSC;N1 冗余于激活/IFN/DLD-activated 或纯噪声。增量信息接近零。
</content>
</invoke>
