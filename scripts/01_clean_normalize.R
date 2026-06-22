# 01_clean_normalize.R —— 缺失过滤 → 半最小值填补 → 总量归一化 → log2 → QC 图
# 输入: results/tables/00_raw_matrix.csv, 00_sample_metadata.csv
# 输出: results/tables/01_normalized_matrix.csv
#       results/figures/01_QC_boxplot_raw.{pdf,png} 01_QC_boxplot_norm.{pdf,png}
#       results/figures/01_QC_total_intensity.{pdf,png}
# 注: NMR 靶向定量, 缺失极少; 0 值视为低于检测限, 半最小值填补; 总量归一化校正样本间总浓度差异。

source(file.path(dirname(sub("^--file=","",commandArgs(FALSE)[grepl("^--file=",commandArgs(FALSE))])), "_common.R"))

main <- function() {
  cat("== 01 清洗与归一化 ==\n")
  X <- as.matrix(read.csv(file.path(TAB_DIR,"00_raw_matrix.csv"), row.names=1, check.names=FALSE))
  meta <- read.csv(file.path(TAB_DIR,"00_sample_metadata.csv"), stringsAsFactors=FALSE)

  # 1) 0 视为缺失(低于检测限), 半最小值填补
  X[X==0] <- NA
  n_na <- sum(is.na(X))
  cat(sprintf("0/缺失值: %d (%.2f%%) → 半最小值填补\n", n_na, n_na/length(X)*100))
  X <- half_min_impute(X)

  # 2) 总量归一化: 每样本按总浓度缩放到所有样本总量的中位数(校正进样/浓度差异)
  col_tot <- colSums(X, na.rm=TRUE)
  scale_f <- median(col_tot) / col_tot
  Xn <- sweep(X, 2, scale_f, "*")

  # 3) log2 变换(丰度跨多个数量级)
  Xlog <- log2(Xn)

  save_table(Xlog, "01_normalized_matrix", row.names=TRUE)

  # ── QC 图(图内英文) ──
  # 原始 log2 箱线(归一化前)
  raw_log <- log2(X)
  df_raw <- data.frame(sample=rep(colnames(raw_log), each=nrow(raw_log)),
                       value=as.vector(raw_log))
  df_raw <- df_raw[order(df_raw$sample), ]
  # 样本太多(699), 箱线按样本会过密; 改画每代谢物分布更可读
  long_raw <- data.frame(metabolite=rep(rownames(raw_log), ncol(raw_log)), value=as.vector(raw_log))
  long_norm <- data.frame(metabolite=rep(rownames(Xlog), ncol(Xlog)), value=as.vector(Xlog))

  p1 <- ggplot(long_raw, aes(x=metabolite, y=value)) +
    geom_boxplot(outlier.size=0.3, linewidth=LW, fill="#00468A22") +
    labs(x=NULL, y="log2 abundance", title="Per-metabolite distribution (before normalization)") +
    theme_pub_bw() + theme(axis.text.x=element_text(angle=90, hjust=1, vjust=0.5, size=6))
  savefig(p1, "01_QC_boxplot_raw", w=7, h=4)

  p2 <- ggplot(long_norm, aes(x=metabolite, y=value)) +
    geom_boxplot(outlier.size=0.3, linewidth=LW, fill="#EC000022") +
    labs(x=NULL, y="log2 normalized abundance", title="Per-metabolite distribution (after total-sum normalization)") +
    theme_pub_bw() + theme(axis.text.x=element_text(angle=90, hjust=1, vjust=0.5, size=6))
  savefig(p2, "01_QC_boxplot_norm", w=7, h=4)

  # 样本总强度条(归一化前后), 取前 60 样本可视化即可
  idx <- 1:min(60, ncol(X))
  df_tic <- rbind(
    data.frame(sample=colnames(X)[idx], total=colSums(X)[idx], stage="raw"),
    data.frame(sample=colnames(Xn)[idx], total=colSums(Xn)[idx], stage="normalized"))
  df_tic$sample <- factor(df_tic$sample, levels=colnames(X)[idx])
  df_tic$stage <- factor(df_tic$stage, levels=c("raw","normalized"))
  p3 <- ggplot(df_tic, aes(x=sample, y=total, fill=stage)) +
    geom_col(position="dodge", width=0.7) +
    scale_fill_manual(values=c("raw"="#00468A","normalized"="#EC0000")) +
    labs(x="Sample (first 60)", y="Total intensity", title="Total intensity before/after normalization") +
    theme_pub_bw() + theme(axis.text.x=element_blank(), axis.ticks.x=element_blank())
  savefig(p3, "01_QC_total_intensity", w=7, h=3.2)

  cat("== 01 完成 ==\n")
}

if (sys.nframe() == 0) main()
