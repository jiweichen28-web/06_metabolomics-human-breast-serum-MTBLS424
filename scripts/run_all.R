# run_all.R —— 按编号依次跑 00→04 (聚合器)
# 注: 每步作为独立 Rscript 子进程运行(与单独跑完全一致), 避免 source() 跳过 main() 的陷阱。
# 运行: Rscript scripts/run_all.R

.DIR  <- dirname(sub("^--file=","",commandArgs(FALSE)[grepl("^--file=",commandArgs(FALSE))]))
.RBIN <- file.path(R.home("bin"), "Rscript")
.STEPS <- c("00_setup_and_load.R","01_clean_normalize.R","02_pca_plsda.R",
            "03_diff_metabolites.R","04_pathway_survival.R")

for (.s in .STEPS) {
  cat(sprintf("\n===== 运行 %s =====\n", .s))
  code <- system2(.RBIN, shQuote(file.path(.DIR, .s)), stdout="", stderr="")
  if (code != 0) stop(sprintf("步骤 %s 失败 (exit %d)", .s, code))
}
cat("\n===== run_all 全部完成 =====\n")
