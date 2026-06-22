# 00_install_packages.R —— 依赖安装 (仅首次)
# 运行: Rscript scripts/00_install_packages.R

cran <- c("dplyr", "tidyr", "ggplot2", "ggrepel", "pheatmap", "RColorBrewer",
          "pROC", "survival", "survminer", "randomForest")
# 人类是模式物种: 代谢物可映射 HMDB/KEGG, 可做真通路富集(对照 03 硅藻退到化学类别)
bioc <- c()  # 通路富集走 MetaboAnalystR 或在线 MSEA; 基础统计用 CRAN 即可

for (p in cran) if (!requireNamespace(p, quietly=TRUE)) install.packages(p, repos="https://cloud.r-project.org")
if (length(bioc)) {
  if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org")
  for (p in bioc) if (!requireNamespace(p, quietly=TRUE)) BiocManager::install(p, update=FALSE, ask=FALSE)
}

cat("依赖检查完成。\n")
