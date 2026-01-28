# R 测试脚本：输出一次迭代后的中间值
# 用法: pixi run Rscript test_one_iteration.R

.libPaths(c("/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE_lib", .libPaths()))
library(SAIGE)

setwd("/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE/extdata")

cat("=== R 版本一次迭代测试 ===\n")
cat("使用 set.seed(200)\n")
cat("初始 tau = c(1, 0.5)\n\n")

# 运行 fitNULLGLMM
# 注意：需要修改 SAIGE C++ 代码来输出中间值
# 在 SAIGE_fitGLMM_fast.cpp 的 fitGLMMAIREML_binary_step1 函数中添加输出

fitNULLGLMM(
  plinkFile = "input/plinkforGRM_1000samples_10kMarkers",
  phenoFile = "input/pheno_1000samples.txt",
  phenoCol = "y",
  sampleIDColinphenoFile = "IID",
  traitType = "binary",
  outputPrefix = "/tmp/R_iteration_test",
  nThreads = 4,
  tauInit = c(1, 0.5),  # 与 C++ 相同的初始值
  IsOverwriteVarianceRatioFile = TRUE
)

load("/tmp/R_iteration_test.rda")
cat("\n=== 最终结果 ===\n")
cat("tau[0] =", modglmm$theta[1], "\n")
cat("tau[1] =", modglmm$theta[2], "\n")
