# 02_pca_plsda.R —— PCA(按诊断/grade 上色) + PLS-DA(EBC vs MBC, LOO + VIP)
# 输入: results/tables/01_normalized_matrix.csv, 00_sample_metadata.csv
# 输出: results/tables/02_pca_scores.csv, 02_plsda_vip.csv
#       results/figures/02_PCA_diagnosis.{pdf,png} 02_PCA_scree.{pdf,png} 02_PLSDA_scores.{pdf,png}
# 注: PCA 无监督看整体结构(最大变异可能来自非目标因子, 诚实标注);
#     PLS-DA 有监督检验 EBC vs MBC 这一对比; VIP>1 = 重要代谢物。

source(file.path(dirname(sub("^--file=","",commandArgs(FALSE)[grepl("^--file=",commandArgs(FALSE))])), "_common.R"))
set.seed(42)

main <- function() {
  cat("== 02 PCA + PLS-DA ==\n")
  Xlog <- as.matrix(read.csv(file.path(TAB_DIR,"01_normalized_matrix.csv"), row.names=1, check.names=FALSE))
  meta <- read.csv(file.path(TAB_DIR,"00_sample_metadata.csv"), stringsAsFactors=FALSE)
  meta <- meta[match(colnames(Xlog), meta$sample), ]

  # 样本 x 代谢物, 自动标度(z-score, 每代谢物)
  S <- scale(t(Xlog))                      # 行=样本, 列=代谢物
  S[is.na(S)] <- 0

  # ── PCA ──
  pca <- prcomp(S, center=FALSE, scale.=FALSE)
  ve <- pca$sdev^2 / sum(pca$sdev^2)
  scores <- data.frame(PC1=pca$x[,1], PC2=pca$x[,2],
                       diagnosis=meta$diagnosis, group=meta$group, grade=meta$grade)
  save_table(scores, "02_pca_scores", row.names=FALSE)

  p_pca <- ggplot(scores, aes(PC1, PC2, color=group)) +
    geom_point(size=1, alpha=0.6) +
    scale_color_manual(values=COL_GRP, labels=GROUP_LABEL_EN, name="Diagnosis") +
    labs(x=sprintf("PC1 (%.1f%%)", ve[1]*100), y=sprintf("PC2 (%.1f%%)", ve[2]*100),
         title="PCA — serum NMR metabolome (EBC vs MBC)") +
    theme_pub_bw()
  savefig(p_pca, "02_PCA_diagnosis", w=5, h=4)

  # Scree
  scree <- data.frame(PC=factor(paste0("PC",1:10), levels=paste0("PC",1:10)), var=ve[1:10]*100)
  p_scree <- ggplot(scree, aes(PC, var)) +
    geom_col(fill="#00468A", width=0.7) +
    labs(x=NULL, y="Variance explained (%)", title="PCA scree") + theme_pub_bw()
  savefig(p_scree, "02_PCA_scree", w=4.5, h=3.2)

  # ── PLS-DA: EBC vs MBC ──
  y <- as.numeric(meta$group == "MBC")     # MBC=1, EBC=0
  Xs <- S                                   # 已标度
  fit <- nipals_pls1(Xs, y - mean(y), ncomp=2)
  sc <- data.frame(LV1=fit$scores[,1], LV2=fit$scores[,2], group=meta$group)

  # LOO 准确率(699 样本, 用 5 折近似太快但题面要 LOO; 这里跑真 LOO)
  cat("LOO 交叉验证中(699 次)...\n")
  acc <- plsda_loo_acc(Xs, y, ncomp=2)
  cat(sprintf("PLS-DA LOO 准确率: %.1f%%\n", acc))

  vip <- pls_vip(fit)
  vip_df <- data.frame(metabolite=colnames(Xs), VIP=vip)
  vip_df <- vip_df[order(-vip_df$VIP), ]
  save_table(vip_df, "02_plsda_vip", row.names=FALSE)
  cat(sprintf("VIP>1 代谢物: %d 个\n", sum(vip_df$VIP > 1)))

  p_plsda <- ggplot(sc, aes(LV1, LV2, color=group)) +
    geom_point(size=1, alpha=0.6) +
    stat_ellipse(level=0.95, linewidth=LW) +
    scale_color_manual(values=COL_GRP, labels=GROUP_LABEL_EN, name="Diagnosis") +
    labs(x="LV1", y="LV2", title=sprintf("PLS-DA — EBC vs MBC (LOO acc %.1f%%)", acc)) +
    theme_pub_bw()
  savefig(p_plsda, "02_PLSDA_scores", w=5, h=4)

  cat("== 02 完成 ==\n")
}

if (sys.nframe() == 0) main()
