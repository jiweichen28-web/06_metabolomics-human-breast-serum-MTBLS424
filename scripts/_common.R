# _common.R —— 项目共享配置与函数 (R 版)
# 人类血清代谢组: ER+ 早期乳腺癌复发风险 (MetaboLights MTBLS424, NMR)
# 严格遵循固定绘图规范: 8pt 字体, theme_pub_bw, 每图 PDF + 300ppi PNG, COL 配色
# 图内文字一律英文(文件名+标签), 代码注释中文; 路径全部相对项目根
# 本文件自动定位项目根并 setwd, 故从任意目录运行均可:
#   Rscript scripts/00_setup_and_load.R

suppressMessages({library(ggplot2); library(dplyr); library(tidyr); library(pheatmap)})

# ── 自动定位项目根: 取本脚本路径 -> 上溯一级(scripts -> 根), 再 setwd ──
.find_proj_root <- function() {
  a <- commandArgs(FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f) == 0) {
    for (i in sys.nframe():1) { of <- sys.frame(i)$ofile; if (!is.null(of)) { f <- of; break } }
  }
  if (length(f) == 0 || is.na(f[1]) || f[1] == "") return(NULL)
  d <- dirname(normalizePath(f[1], winslash="/", mustWork=FALSE))
  normalizePath(file.path(d, ".."), winslash="/", mustWork=FALSE)
}
.root <- .find_proj_root()
if (!is.null(.root) && dir.exists(file.path(.root, "data"))) setwd(.root)

# ── 输出目录 ──
FIG_DIR <- "results/figures"; TAB_DIR <- "results/tables"
for (d in c(FIG_DIR, TAB_DIR)) if (!dir.exists(d)) dir.create(d, recursive=TRUE)

# ── 数据集常量 ──
ACCESSION <- "MTBLS424"
SPECIES   <- "Homo sapiens"
# ISA-Tab 文件 (用户下载后置于 data/)
MAF_FILE    <- "data/m_MTBLS424_breast_cancer_metabolite_profiling_NMR_spectroscopy_v2_maf.tsv"
SAMPLE_FILE <- "data/s_MTBLS424.txt"
ASSAY_FILE  <- "data/a_MTBLS424_breast_cancer_metabolite_profiling_NMR_spectroscopy.txt"

# 实验分组: 早期乳腺癌(EBC) vs 转移性乳腺癌(MBC); EBC 内再分复发/未复发
# 具体因子列名以 P2 校验样本表后为准
CONTROL <- "EBC"; CASE <- "MBC"
# 图内英文标签
GROUP_LABEL_EN <- c("EBC"="Early BC", "MBC"="Metastatic BC")

# 差异判定阈值
FC_THR <- log2(1.5); FDR_THR <- 0.05

# ── 绘图风格 (8pt, 黑色描边, 无网格; 图内文字一律英文) ──
FONT_SIZE <- 8
PT <- FONT_SIZE / 2.845          # geom 字体 pt -> mm
LW <- 0.5 / 2.1333               # 线宽 0.5pt -> linewidth
PLOT_FAMILY <- "sans"            # 图内英文用无衬线
COL7 <- c("#00468A","#EC0000","#42B540","#0099B4","#925E9F","#FCAE91","#AC002A")
# 2 组对比配色: EBC=深蓝, MBC=正红
COL_GRP <- c("EBC"="#00468A", "MBC"="#EC0000")

theme_pub_bw <- function() {
  theme_bw(base_size=FONT_SIZE) +
    theme(
      text         =element_text(size=FONT_SIZE, color="black", face="plain", family=PLOT_FAMILY),
      plot.title   =element_text(size=FONT_SIZE, color="black", face="plain", family=PLOT_FAMILY, hjust=0.5),
      axis.title   =element_text(size=FONT_SIZE, color="black", face="plain", family=PLOT_FAMILY),
      axis.text    =element_text(size=FONT_SIZE, color="black", face="plain", family=PLOT_FAMILY),
      legend.title =element_text(size=FONT_SIZE, color="black", face="plain", family=PLOT_FAMILY),
      legend.text  =element_text(size=FONT_SIZE, color="black", face="plain", family=PLOT_FAMILY),
      strip.text   =element_text(size=FONT_SIZE, color="black", face="plain", family=PLOT_FAMILY),
      panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
      panel.border =element_rect(color="black", fill=NA, linewidth=LW),
      axis.line    =element_blank(),
      axis.ticks   =element_line(color="black", linewidth=LW),
      panel.background =element_rect(fill="transparent", color=NA),
      plot.background  =element_rect(fill="transparent", color=NA),
      legend.background=element_rect(fill="transparent", color=NA),
      legend.key   =element_rect(fill="transparent", color=NA))
}

# 同时保存 PDF 矢量 + PNG 300ppi (图内英文, 普通设备即可)
savefig <- function(p, name, w=5, h=4) {
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), p, width=w, height=h)
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), p, width=w, height=h, dpi=300)
  cat(sprintf("   [fig] %s.pdf / .png\n", name))
}

save_table <- function(df, name, row.names=TRUE) {
  path <- file.path(TAB_DIR, paste0(name, ".csv"))
  write.csv(df, path, row.names=row.names, fileEncoding="UTF-8")
  cat(sprintf("   [tab] %s.csv  (%d x %d)\n", name, nrow(df), ncol(df)))
  invisible(path)
}

# ── 数据加载 ──

# 读样本表 -> 样本 + 5 个临床因子(诊断/复发/grade/随访时间/样本类型)
# 列名已在 P2 核验(s_MTBLS424.txt, 699 样本):
#   Sample Name                              样本 ID (连 MAF 列)
#   Factor Value[Breast cancer diagnosis]    Early / Metastatic -> EBC/MBC 主分组
#   Factor Value[Breast cancer relapse]      No / Yes           -> 复发事件
#   Factor Value[Histological grade]         1 / 2 / 3          -> 协变量
#   Factor Value[Time to relapse]            数值(年)            -> 生存时间轴
load_sample_meta <- function() {
  s <- read.delim(SAMPLE_FILE, check.names=FALSE, stringsAsFactors=FALSE)
  meta <- data.frame(
    sample    = s[["Sample Name"]],
    diagnosis = s[["Factor Value[Breast cancer diagnosis]"]],
    relapse   = s[["Factor Value[Breast cancer relapse]"]],
    grade     = s[["Factor Value[Histological grade]"]],
    time      = suppressWarnings(as.numeric(s[["Factor Value[Time to relapse]"]])),
    stringsAsFactors = FALSE)
  # 诊断映射到项目统一缩写 EBC/MBC
  meta$group <- c("Early"="EBC", "Metastatic"="MBC")[meta$diagnosis]
  meta
}

# MAF 固定注释列(其余为样本丰度列); 本数据是 NMR, 注释列为 chemical_shift/multiplicity
# (不同于 LC/GC-MS 的 mass_to_charge/retention_time/fragmentation)
.anno_cols <- c("database_identifier","chemical_formula","smiles","inchi",
  "metabolite_identification","chemical_shift","multiplicity","taxid","species",
  "database","database_version","reliability","uri","search_engine","search_engine_score")
.stat_cols <- c("smallmolecule_abundance_sub","smallmolecule_abundance_stdev_sub",
  "smallmolecule_abundance_std_error_sub")

# 加载 MAF -> 代谢物 x 样本矩阵, 同名代谢物按均值合并去重
# 注: NMR MAF 的样本丰度列名是数字样本号(15002 等); 另有同数量的 BC_SE_*.rar 原始谱
#     文件名占位列, 必须剔除(只保留与样本表 Sample Name 对得上的真实样本列)
load_metabolites <- function(sample_ids=NULL) {
  maf <- read.delim(MAF_FILE, check.names=FALSE, stringsAsFactors=FALSE)
  cols <- setdiff(colnames(maf), c(.anno_cols, .stat_cols))
  cols <- cols[!grepl("\\.rar$", cols)]                 # 去原始谱占位列
  if (!is.null(sample_ids)) cols <- intersect(cols, sample_ids)  # 只留真实样本
  X <- as.matrix(sapply(maf[, cols, drop=FALSE], function(z) suppressWarnings(as.numeric(z))))
  rownames(X) <- maf$metabolite_identification
  if (any(duplicated(rownames(X)))) {
    X <- t(sapply(split(seq_len(nrow(X)), rownames(X)),
                  function(idx) colMeans(X[idx,,drop=FALSE], na.rm=TRUE)))
  }
  X
}

# 半最小值填补(代谢组缺失=低于检测限, 用行非空最小值/2)
half_min_impute <- function(X) {
  for (i in seq_len(nrow(X))) {
    r <- X[i,]
    if (any(is.na(r)) && any(!is.na(r))) X[i, is.na(r)] <- min(r, na.rm=TRUE)/2
  }
  X
}

# BH-FDR
bh_fdr <- function(p) p.adjust(p, method="BH")

# ── 手写 NIPALS PLS1 + VIP + LOO (无 ropls/mixOmics 依赖) ──
nipals_pls1 <- function(X, y, ncomp=2) {
  X <- as.matrix(X); y <- as.numeric(y); n <- nrow(X); p <- ncol(X)
  Xr <- X; yr <- y
  Tt <- matrix(0,n,ncomp); W <- matrix(0,p,ncomp); P <- matrix(0,p,ncomp); Q <- numeric(ncomp)
  for (a in 1:ncomp) {
    w <- t(Xr) %*% yr; w <- w/sqrt(sum(w^2))
    tt <- Xr %*% w; q <- sum(yr*tt)/sum(tt*tt); pp <- t(Xr) %*% tt/sum(tt*tt)
    Xr <- Xr - tt %*% t(pp); yr <- yr - q*tt
    Tt[,a] <- tt; W[,a] <- w; P[,a] <- pp; Q[a] <- q
  }
  list(scores=Tt, weights=W, loadings=P, q=Q, ncomp=ncomp)
}
pls_vip <- function(fit) {
  W <- fit$weights; Tt <- fit$scores; Q <- fit$q; p <- nrow(W); ncomp <- fit$ncomp
  ssy <- (Q^2)*colSums(Tt^2); total <- sum(ssy)
  sapply(1:p, function(i) {
    wgt <- sapply(1:ncomp, function(a) (W[i,a]/sqrt(sum(W[,a]^2)))^2)
    sqrt(p*sum(ssy*wgt)/total) })
}
pls_predict <- function(fit, Xnew) {
  B <- fit$weights %*% solve(t(fit$loadings) %*% fit$weights) %*% fit$q
  as.numeric(Xnew %*% B)
}
plsda_loo_acc <- function(X, y, ncomp=2) {
  n <- nrow(X); correct <- 0
  for (i in 1:n) {
    mu <- colMeans(X[-i,]); sdv <- apply(X[-i,], 2, sd); sdv[sdv==0] <- 1
    Xtr <- scale(X[-i,], center=mu, scale=sdv)
    ym <- mean(y[-i]); fit <- nipals_pls1(Xtr, y[-i]-ym, ncomp)
    xte <- (X[i,]-mu)/sdv
    pred <- as.numeric(pls_predict(fit, matrix(xte,1)) + ym > 0.5)
    correct <- correct + (pred == y[i])
  }
  correct/n*100
}
