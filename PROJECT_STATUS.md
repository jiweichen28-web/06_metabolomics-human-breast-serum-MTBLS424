# PROJECT_STATUS — 06 人类血清代谢组（乳腺癌复发, MTBLS424）

> 图内英文、代码注释中文、README/笔记中文。

## 一句话定位
人类血清 ¹H-NMR 代谢组（MetaboLights MTBLS424），主分析 EBC vs MBC，并复现原文用 EBC-vs-MBC 分类器构建早期患者复发风险评分。对照项目 03（硅藻盐胁迫代谢组），演示"人 vs 非模式物种"代谢组下游差异。

## 流程位置：harness 8 阶段
- P0 INTAKE ✅　P1 SCAFFOLD ✅　P2 DATA ✅　P3 IMPLEMENT ✅
- P4 RESULTS ✅　P5 SHIP ✅　P6 LEARN ✅　P7 CLOSE ✅（完成）

## 与 03 的关键差异（本项目演示点）
1. 真临床元数据（诊断/复发/grade/随访时间）→ 生存分析的主角
2. 平台 NMR（03 是 LC-MS+GC-MS）
3. 真 KEGG 通路映射（人代谢物注释完整；03 退到化学类别）
4. 生存/复发下游：RF 复发风险评分 + ROC + KM + Cox（03 没有）
5. 语言单 R（03 是 Python+R 双跑）

## 主要结果（真实数字）
- 22 代谢物 × 699 样本（EBC 590 / MBC 109）；缺失 0%（345 个 0 值半最小值填补）
- PLS-DA EBC vs MBC：LOO 准确率 89.4%，VIP>1 共 10 个
- 差异代谢物 6 个（上调 choline/acetate；下调 D-glucose/citric acid/L-glutamine/D-mannose）
- 通路富集：12 通路覆盖，p<0.05 富集 0 条（22 代谢物背景太小，统计功效弱）
- 复发风险（复现原文"误判为 MBC"思路，严格 held-out）：AUC=0.478、KM p=0.54、Cox HR=1.47（p=0.33）
  → 22 个已鉴定代谢物对复发几乎无预测力，弱于原文 0.747（原文用完整 CPMG 谱数百 bin）

## 核心教训
1. 数据泄漏验证：不隔离训练/评估时 AUC 虚高到 0.67、KM p=5e-13、HR=15.8；严格 held-out 后回落随机水平。
2. 强弱结果并存：主分析（EBC vs MBC，LOO 89.4%）稳健；复发预测诚实标注为弱（数据粒度限制）。
3. NMR MAF 注释列是 chemical_shift/multiplicity（非 MS 的 m/z），且样本列混有 .rar 原始谱占位列需剔除。

## 交付物
- 代码：scripts/ 00–04 + run_all + _common
- 结果：13 图（PDF+PNG）+ 9 表（CSV）
- GitHub：见顶层 README 索引
- 经验笔记：notes-lessons/No.06（不入库）
