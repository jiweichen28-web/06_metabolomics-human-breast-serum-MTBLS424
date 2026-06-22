# 00_setup_and_load.R —— 读 MAF 矩阵 + 样本表 → 代谢物 x 样本矩阵 → 关联临床因子
#   (诊断 EBC/MBC, grade, 复发状态, 随访时间) → 存原始矩阵与样本元数据
# 输入: data/m_MTBLS424_..._maf.tsv, data/s_MTBLS424.txt
# 输出: results/tables/00_raw_matrix.csv, 00_sample_metadata.csv
# 注: 人临床元数据是后续生存/复发分析的主角(对照 03 只有盐度×时间两因子)。

source(file.path(dirname(sub("^--file=","",commandArgs(FALSE)[grepl("^--file=",commandArgs(FALSE))])), "_common.R"))

main <- function() {
  cat("== 00 读取数据 ==\n")
  meta <- load_sample_meta()
  cat(sprintf("样本表: %d 样本; 诊断 EBC=%d MBC=%d\n",
              nrow(meta), sum(meta$group=="EBC"), sum(meta$group=="MBC")))

  # 只取与样本表对得上的真实样本列(剔除 .rar 原始谱占位列)
  X <- load_metabolites(sample_ids = meta$sample)
  cat(sprintf("MAF 矩阵: %d 代谢物 x %d 样本\n", nrow(X), ncol(X)))

  # 对齐顺序: 样本元数据按矩阵列顺序排列
  meta <- meta[match(colnames(X), meta$sample), ]
  stopifnot(all(meta$sample == colnames(X)))

  # 缺失情况概览
  miss <- mean(is.na(X)) * 100
  cat(sprintf("整体缺失: %.1f%%\n", miss))

  save_table(X, "00_raw_matrix", row.names=TRUE)
  save_table(meta, "00_sample_metadata", row.names=FALSE)
  cat("== 00 完成 ==\n")
}

if (sys.nframe() == 0) main()
