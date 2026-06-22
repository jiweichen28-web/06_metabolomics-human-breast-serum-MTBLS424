# 03_diff_metabolites.R —— EBC vs MBC 差异代谢物 → 火山/热图/箱线
# 输入: results/tables/01_normalized_matrix.csv, 00_sample_metadata.csv, 02_plsda_vip.csv
# 输出: results/tables/03_diff_metabolites.csv
#       results/figures/03_volcano.{pdf,png} 03_heatmap.{pdf,png} 03_top_boxplot.{pdf,png}
# 注: log2 空间下 log2FC = mean(MBC) - mean(EBC); Welch t 检验; BH-FDR; 合并 02 的 VIP。
#     显著 = |log2FC| >= log2(1.5) 且 FDR < 0.05。

source(file.path(dirname(sub("^--file=","",commandArgs(FALSE)[grepl("^--file=",commandArgs(FALSE))])), "_common.R"))
set.seed(42)

main <- function() {
  cat("== 03 差异代谢物 EBC vs MBC ==\n")
  Xlog <- as.matrix(read.csv(file.path(TAB_DIR,"01_normalized_matrix.csv"), row.names=1, check.names=FALSE))
  meta <- read.csv(file.path(TAB_DIR,"00_sample_metadata.csv"), stringsAsFactors=FALSE)
  meta <- meta[match(colnames(Xlog), meta$sample), ]

  ebc <- which(meta$group=="EBC"); mbc <- which(meta$group=="MBC")
  res <- data.frame(metabolite=rownames(Xlog), stringsAsFactors=FALSE)
  res$log2FC <- rowMeans(Xlog[,mbc]) - rowMeans(Xlog[,ebc])      # MBC 相对 EBC
  res$p <- sapply(seq_len(nrow(Xlog)), function(i)
    tryCatch(t.test(Xlog[i,mbc], Xlog[i,ebc])$p.value, error=function(e) NA))
  res$FDR <- bh_fdr(res$p)

  # 合并 VIP
  vip <- read.csv(file.path(TAB_DIR,"02_plsda_vip.csv"), stringsAsFactors=FALSE)
  res <- merge(res, vip, by="metabolite", all.x=TRUE)

  res$sig <- ifelse(abs(res$log2FC) >= FC_THR & res$FDR < FDR_THR,
                    ifelse(res$log2FC > 0, "Up", "Down"), "NS")
  res <- res[order(res$FDR), ]
  save_table(res, "03_diff_metabolites", row.names=FALSE)
  cat(sprintf("显著: %d (上调 %d / 下调 %d)\n",
              sum(res$sig!="NS"), sum(res$sig=="Up"), sum(res$sig=="Down")))

  # ── 火山图 ──
  res$neglogFDR <- -log10(res$FDR)
  p_vol <- ggplot(res, aes(log2FC, neglogFDR, color=sig)) +
    geom_point(size=1.2) +
    geom_vline(xintercept=c(-FC_THR, FC_THR), linetype="dashed", linewidth=LW, color="grey50") +
    geom_hline(yintercept=-log10(FDR_THR), linetype="dashed", linewidth=LW, color="grey50") +
    ggrepel::geom_text_repel(data=subset(res, sig!="NS"),
      aes(label=metabolite), size=PT, max.overlaps=20, segment.size=LW) +
    scale_color_manual(values=c("Up"="#EC0000","Down"="#00468A","NS"="grey70"), name=NULL) +
    labs(x="log2FC (MBC / EBC)", y="-log10 FDR",
         title=sprintf("Volcano — MBC vs EBC (Up %d, Down %d)", sum(res$sig=="Up"), sum(res$sig=="Down"))) +
    theme_pub_bw()
  savefig(p_vol, "03_volcano", w=5.5, h=4.2)

  # ── 热图(显著代谢物, z-score) ──
  sig_mets <- res$metabolite[res$sig!="NS"]
  if (length(sig_mets) >= 2) {
    M <- Xlog[sig_mets, , drop=FALSE]
    Mz <- t(scale(t(M)))
    Mz[is.na(Mz)] <- 0
    Mz[Mz >  3] <-  3; Mz[Mz < -3] <- -3
    ord <- order(meta$group)                          # EBC 在前, MBC 在后
    ann <- data.frame(Diagnosis = GROUP_LABEL_EN[meta$group[ord]])
    rownames(ann) <- colnames(Mz)[ord]
    ann_col <- list(Diagnosis = c("Early BC"="#00468A","Metastatic BC"="#EC0000"))
    png(file.path(FIG_DIR,"03_heatmap.png"), width=7, height=4.5, units="in", res=300)
    pheatmap(Mz[, ord], cluster_cols=FALSE, show_colnames=FALSE,
             annotation_col=ann, annotation_colors=ann_col,
             color=colorRampPalette(c("#00468A","white","#EC0000"))(50),
             fontsize=8, main="Significant metabolites (z-score), EBC | MBC")
    dev.off()
    pdf(file.path(FIG_DIR,"03_heatmap.pdf"), width=7, height=4.5)
    pheatmap(Mz[, ord], cluster_cols=FALSE, show_colnames=FALSE,
             annotation_col=ann, annotation_colors=ann_col,
             color=colorRampPalette(c("#00468A","white","#EC0000"))(50),
             fontsize=8, main="Significant metabolites (z-score), EBC | MBC")
    dev.off()
    cat("   [fig] 03_heatmap.pdf / .png\n")
  }

  # ── top 代谢物分组箱线(取 FDR 最小的 6 个) ──
  topm <- head(res$metabolite[res$sig!="NS"], 6)
  if (length(topm) >= 1) {
    long <- do.call(rbind, lapply(topm, function(m)
      data.frame(metabolite=m, value=Xlog[m,], group=meta$group)))
    long$group <- factor(long$group, levels=c("EBC","MBC"))
    p_box <- ggplot(long, aes(group, value, fill=group)) +
      geom_boxplot(outlier.size=0.3, linewidth=LW) +
      facet_wrap(~metabolite, scales="free_y", ncol=3) +
      scale_fill_manual(values=COL_GRP, labels=GROUP_LABEL_EN, name="Diagnosis") +
      scale_x_discrete(labels=GROUP_LABEL_EN) +
      labs(x=NULL, y="log2 normalized abundance", title="Top differential metabolites") +
      theme_pub_bw()
    savefig(p_box, "03_top_boxplot", w=6.5, h=4.5)
  }

  cat("== 03 完成 ==\n")
}

if (sys.nframe() == 0) main()
