# 04_pathway_survival.R —— 通路富集 + 复发风险(RF/ROC) + 生存(KM/Cox)
# 输入: results/tables/01_normalized_matrix.csv, 00_sample_metadata.csv, 03_diff_metabolites.csv
# 输出: results/tables/04_pathway_enrichment.csv, 04_rf_importance.csv, 04_cox.csv
#       results/figures/04_pathway_bar.{pdf,png} 04_recurrence_roc.{pdf,png}
#                       04_KM_riskgroup.{pdf,png} 04_rf_importance.{pdf,png}
# 注: 人血清代谢物 KEGG/HMDB 注释完整 → 做真通路富集(对照 03 硅藻退到化学类别);
#     复发分析只用早期患者(EBC, 有 relapse 与 time), 随机森林复风险评分对标原文 AUC≈0.747。

suppressMessages({library(pROC); library(survival); library(survminer); library(randomForest)})
source(file.path(dirname(sub("^--file=","",commandArgs(FALSE)[grepl("^--file=",commandArgs(FALSE))])), "_common.R"))
set.seed(42)

# 22 个 NMR 代谢物 → KEGG 通路手工映射(标准血清代谢物, 通路归属明确)
# 仅纳入本 panel 覆盖到的核心通路
PATHWAY_MAP <- list(
  "Aminoacyl-tRNA biosynthesis" = c("L-leucine","L-isoleucine","L-valine","L-alanine","L-methionine",
    "glycine","L-proline","L-tyrosine","L-histidine","L-phenylalanine","L-glutamic acid","L-glutamine"),
  "Valine, leucine and isoleucine biosynthesis" = c("L-leucine","L-isoleucine","L-valine"),
  "Alanine, aspartate and glutamate metabolism" = c("L-alanine","L-glutamic acid","L-glutamine","citric acid"),
  "Glycine, serine and threonine metabolism" = c("glycine","creatine","choline","(S)-lactic acid"),
  "Glyoxylate and dicarboxylate metabolism" = c("citric acid","glycine","formate","(S)-lactic acid"),
  "Citrate cycle (TCA cycle)" = c("citric acid","(S)-lactic acid"),
  "Glycolysis / Gluconeogenesis" = c("D-glucose","(S)-lactic acid","acetate"),
  "Fructose and mannose metabolism" = c("D-mannose","D-glucose"),
  "Phenylalanine, tyrosine and tryptophan biosynthesis" = c("L-phenylalanine","L-tyrosine"),
  "Synthesis and degradation of ketone bodies" = c("(R)-3-hydroxybutyrate","acetate"),
  "Glycerophospholipid metabolism" = c("choline"),
  "Arginine and proline metabolism" = c("L-proline","L-glutamic acid","creatine","creatinine")
)

main <- function() {
  cat("== 04 通路富集 + 复发生存 ==\n")
  Xlog <- as.matrix(read.csv(file.path(TAB_DIR,"01_normalized_matrix.csv"), row.names=1, check.names=FALSE))
  meta <- read.csv(file.path(TAB_DIR,"00_sample_metadata.csv"), stringsAsFactors=FALSE)
  meta <- meta[match(colnames(Xlog), meta$sample), ]
  diff <- read.csv(file.path(TAB_DIR,"03_diff_metabolites.csv"), stringsAsFactors=FALSE)

  allmet <- rownames(Xlog); N <- length(allmet)
  hits <- diff$metabolite[diff$sig != "NS"]; K <- length(hits)

  # ── (1) 通路富集: 超几何(ORA), 背景=22 个 panel 代谢物 ──
  enr <- do.call(rbind, lapply(names(PATHWAY_MAP), function(pw) {
    inpw <- intersect(PATHWAY_MAP[[pw]], allmet); n <- length(inpw)
    k <- length(intersect(inpw, hits))
    p <- if (n>0) phyper(k-1, K, N-K, n, lower.tail=FALSE) else NA
    data.frame(pathway=pw, size=n, hits=k, hit_metabolites=paste(intersect(inpw,hits),collapse=";"),
               p=p, stringsAsFactors=FALSE)
  }))
  enr$FDR <- bh_fdr(enr$p)
  enr <- enr[order(enr$p), ]
  save_table(enr, "04_pathway_enrichment", row.names=FALSE)
  cat(sprintf("通路: %d 条; p<0.05 富集 %d 条\n", nrow(enr), sum(enr$p<0.05, na.rm=TRUE)))

  # 通路富集条形图(按 -log10 p, 标注命中数)
  enr_plot <- subset(enr, hits > 0)
  enr_plot$pathway <- factor(enr_plot$pathway, levels=rev(enr_plot$pathway))
  p_pw <- ggplot(enr_plot, aes(x=pathway, y=-log10(p), fill=hits)) +
    geom_col(width=0.7) + coord_flip() +
    geom_hline(yintercept=-log10(0.05), linetype="dashed", linewidth=LW, color="grey50") +
    scale_fill_gradient(low="#9ECAE1", high="#08519C", name="Hits") +
    labs(x=NULL, y="-log10 P", title="Metabolite pathway enrichment (MBC vs EBC hits)") +
    theme_pub_bw()
  savefig(p_pw, "04_pathway_bar", w=6.5, h=4)

  # ── (2) 复发风险: 复现原文思路 + 严格 train/test 隔离 ──
  # 原文不直接用代谢物预测 relapse, 而是: 训一个 EBC-vs-MBC 分类器, 再看早期(EBC)样本
  # 被"误判为转移性 MBC"的概率 = 复发风险评分(代谢谱越像转移癌 → 隐匿微转移 → 越可能复发)。
  # 训练集 = 长期未复发 EBC(time>=6 & No, 阴性锚点) + 全部 MBC;
  # 评估集 = 训练未用过的 EBC(全部复发 + 短随访未复发), 防数据泄漏(训练样本不进评估)。
  ebc_all <- meta$group=="EBC" & !is.na(meta$relapse) & meta$relapse %in% c("No","Yes")
  Xall <- t(Xlog)                                    # 样本 x 代谢物

  long_ctrl <- meta$group=="EBC" & meta$relapse=="No" & !is.na(meta$time) & meta$time>=6
  train_idx <- which(long_ctrl | meta$group=="MBC")
  y_train <- factor(ifelse(meta$group[train_idx]=="MBC","MBC","EBC"), levels=c("EBC","MBC"))
  cat(sprintf("分类器训练集: %d EBC(长期无复发锚点) + %d MBC\n", sum(y_train=="EBC"), sum(y_train=="MBC")))
  rf <- randomForest(x=Xall[train_idx,], y=y_train, ntree=1000, importance=TRUE)

  # 评估集(对齐原文测试集): 全部复发 EBC + 未复发但随访<6年的 EBC(短随访)
  # 训练锚点(长期无复发 time>=6)不进评估, 严格防泄漏。
  eval_mask <- ebc_all & !(seq_len(nrow(meta)) %in% train_idx)
  ye <- factor(meta$relapse[eval_mask], levels=c("No","Yes"))
  te <- meta$time[eval_mask]
  cat(sprintf("评估集(held-out EBC, 对齐原文): %d 例 (复发 %d / 短随访未复发 %d)\n",
              sum(eval_mask), sum(ye=="Yes"), sum(ye=="No")))

  # 复发风险评分 = 早期样本被预测为 MBC 的概率
  risk_score <- predict(rf, Xall[eval_mask,], type="prob")[, "MBC"]
  roc_rf <- roc(ye, risk_score, quiet=TRUE, levels=c("No","Yes"), direction="<")
  auc_rf <- as.numeric(auc(roc_rf))
  # 方向自检: 复发组评分均值应 >= 未复发组(评分越高越像转移癌)
  md <- mean(risk_score[ye=="Yes"]) - mean(risk_score[ye=="No"])
  cat(sprintf("复发风险评分 held-out AUC: %.3f (原文测试集 ≈0.747); 复发-未复发评分差=%.3f\n", auc_rf, md))

  imp <- data.frame(metabolite=rownames(rf$importance),
                    MeanDecreaseGini=rf$importance[,"MeanDecreaseGini"])
  imp <- imp[order(-imp$MeanDecreaseGini), ]
  save_table(imp, "04_rf_importance", row.names=FALSE)

  # ROC 曲线
  roc_df <- data.frame(fpr=1-roc_rf$specificities, tpr=roc_rf$sensitivities)
  roc_df <- roc_df[order(roc_df$fpr), ]
  p_roc <- ggplot(roc_df, aes(fpr, tpr)) +
    geom_line(color="#EC0000", linewidth=0.7) +
    geom_abline(slope=1, intercept=0, linetype="dashed", linewidth=LW, color="grey50") +
    annotate("text", x=0.62, y=0.12, label=sprintf("held-out AUC = %.3f", auc_rf), size=PT, color="#EC0000") +
    labs(x="1 - Specificity", y="Sensitivity",
         title="Recurrence risk ROC (early BC, held-out test)") +
    coord_equal() + theme_pub_bw()
  savefig(p_roc, "04_recurrence_roc", w=4.5, h=4.5)

  # RF 重要性条形(top 12)
  imp_top <- head(imp, 12); imp_top$metabolite <- factor(imp_top$metabolite, levels=rev(imp_top$metabolite))
  p_imp <- ggplot(imp_top, aes(metabolite, MeanDecreaseGini)) +
    geom_col(fill="#00468A", width=0.7) + coord_flip() +
    labs(x=NULL, y="Mean decrease Gini", title="RF metabolite importance (recurrence)") +
    theme_pub_bw()
  savefig(p_imp, "04_rf_importance", w=5.5, h=4)

  # ── (3) 生存分析: 按复发风险评分中位数分高/低危, KM + Cox ──
  risk_grp <- factor(ifelse(risk_score > median(risk_score), "High", "Low"), levels=c("Low","High"))
  event <- as.numeric(ye=="Yes")
  surv_df <- data.frame(time=te, event=event, risk=risk_grp, grade=meta$grade[eval_mask])
  surv_df <- surv_df[!is.na(surv_df$time), ]

  fit_km <- survfit(Surv(time, event) ~ risk, data=surv_df)
  sd <- survdiff(Surv(time, event) ~ risk, data=surv_df)
  km_p <- 1 - pchisq(sd$chisq, df=length(sd$n)-1)
  cat(sprintf("KM 高/低危 log-rank p = %.4g\n", km_p))

  p_km <- ggsurvplot(fit_km, data=surv_df, pval=TRUE, risk.table=TRUE,
    palette=c("#00468A","#EC0000"), legend.labs=c("Low risk","High risk"),
    xlab="Time to relapse (years)", ylab="Relapse-free probability",
    title="Recurrence-free survival by RF risk group (early BC)",
    ggtheme=theme_pub_bw(), risk.table.fontsize=3)
  pdf(file.path(FIG_DIR,"04_KM_riskgroup.pdf"), width=5.5, height=5.5, onefile=FALSE); print(p_km); dev.off()
  png(file.path(FIG_DIR,"04_KM_riskgroup.png"), width=5.5, height=5.5, units="in", res=300); print(p_km); dev.off()
  cat("   [fig] 04_KM_riskgroup.pdf / .png\n")

  # Cox: 风险评分(连续) + grade 协变量
  cox_df <- data.frame(time=te, event=event, risk_score=risk_score, grade=suppressWarnings(as.numeric(meta$grade[eval_mask])))
  cox_df <- cox_df[!is.na(cox_df$time), ]
  cox <- coxph(Surv(time, event) ~ risk_score + grade, data=cox_df)
  cs <- summary(cox)
  cox_out <- data.frame(term=rownames(cs$coefficients),
    HR=cs$coefficients[,"exp(coef)"], p=cs$coefficients[,"Pr(>|z|)"],
    lower95=cs$conf.int[,"lower .95"], upper95=cs$conf.int[,"upper .95"])
  save_table(cox_out, "04_cox", row.names=FALSE)
  cat(sprintf("Cox: risk_score HR=%.2f (p=%.3g)\n", cox_out$HR[1], cox_out$p[1]))

  cat("== 04 完成 ==\n")
}

if (sys.nframe() == 0) main()
