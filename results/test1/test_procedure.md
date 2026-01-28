# R vs C++ SAIGE 测试流程记录

## 测试环境

### R 版本
- 使用 pixi 环境: `/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE/pixi.toml`
- SAIGE 包路径: `/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE`
- R 库路径: `/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE/.pixi/envs/default/lib/R/library`

### C++ 版本
- 可执行文件: `/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/Jan_13_work/iteration_test/cpp_code/saige-null`
- 源码目录: `/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/Jan_13_work/iteration_test/cpp_code/`

## 测试数据

- **表型文件**: `/tmp/pheno_y_only.txt` (只有 y 和 IID 列，无协变量)
- **基因型文件**: `/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE/extdata/input/plinkforGRM_1000samples_10kMarkers`
- 样本数: 1000
- Markers: 10000 (过滤后 9650)
- MAF 阈值: 0.01
- Missing rate 阈值: 0.15

## R 测试脚本

**文件**: `/tmp/test_r_no_qr.R`
```r
.libPaths(c("/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE/.pixi/envs/default/lib/R/library", .libPaths()))
library(SAIGE)

setwd("/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE/extdata")

fitNULLGLMM(
  plinkFile = "input/plinkforGRM_1000samples_10kMarkers",
  phenoFile = "input/pheno_1000samples.txt",
  phenoCol = "y",
  sampleIDColinphenoFile = "IID",
  traitType = "binary",
  outputPrefix = "/tmp/saige_no_qr",
  nThreads = 4,
  tauInit = c(1, 0.5),
  IsOverwriteVarianceRatioFile = TRUE,
  skipVarianceRatioEstimation = TRUE,
  isCovariateTransform = FALSE  # Disable QR
)
```

**运行命令**:
```bash
~/.pixi/bin/pixi run --manifest-path /Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE/pixi.toml \
  Rscript /tmp/test_r_no_qr.R 2>&1 | tee /tmp/r_no_qr_full_output.txt
```

## C++ 测试配置

**文件**: `/tmp/config_y_only.yaml`
```yaml
fit:
  trait: binary
  nthreads: 4
  loco: false
  use_sparse_grm_to_fit: false
  use_sparse_grm_for_vr: false
  min_maf_grm: 0.01
  max_miss_grm: 0.15
  covariate_qr: false
  diag_one: false
  tol: 0.02
  traceCVcutoff: 0.0025

design:
  csv: /tmp/pheno_y_only.txt
  y_col: y

paths:
  bed: /Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE/extdata/input/plinkforGRM_1000samples_10kMarkers.bed
  bim: /Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE/extdata/input/plinkforGRM_1000samples_10kMarkers.bim
  fam: /Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE/extdata/input/plinkforGRM_1000samples_10kMarkers.fam
  out_prefix: /tmp/cpp_y_only
```

**运行命令**:
```bash
cd /Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/Jan_13_work/iteration_test/cpp_code
./saige-null -c /tmp/config_y_only.yaml
```

## 关键对比命令

### 比较 getCoefficients 输入
```bash
# R
grep -E "getCoefficients.*INPUT|Yvec\[0:5\]|wVec\[0:5\]" /tmp/r_no_qr_full_output.txt

# C++
./saige-null -c /tmp/config_y_only.yaml 2>&1 | grep -E "getCoefficients.*INPUT|Yvec\[0:5\]|wVec\[0:5\]"
```

### 比较 getAIScore 输入/输出
```bash
# R
grep -E "YPAPY|Trace|AI:" /tmp/r_no_qr_full_output.txt

# C++
./saige-null -c /tmp/config_y_only.yaml 2>&1 | grep -E "YPAPY|Trace|AI:"
```

## 第一次 getAIScore 调用对比结果

### 输入匹配 ✅
| 输入 | R | C++ |
|------|---|-----|
| \|Yvec\| | 127.434 | 127.433 |
| \|wVec\| | 2.79534 | 2.79535 |
| tauVec | [1, 0.5] | [1, 0.5] |
| \|Sigma_iY\| | 10.9485 | 10.9483 |
| \|Sigma_iX\| | 2.79518 | 2.79535 |
| \|cov\| | 0.0113133 | 0.0113126 |

### 输出差异 ⚠️
| 输出 | R | C++ | 差异 |
|------|---|-----|------|
| YPAPY | 76.3794 | 76.3792 | ✅ 匹配 |
| Trace | 81.4446 | 80.8991 | ⚠️ 0.55 |
| AI | 13.7847 | 11.2961 | ⚠️ 2.5 |

## tau 更新公式差异

### R SAIGE (glmmkin.ai_PCG_Rcpp_Binary)
```r
# 第一次更新 (line 345) - 保守算法，只用 1 次
tau[2] = max(0, tau0[2] + tau0[2]^2 * (YPAPY - Trace) / n)

# 后续更新 (fitglmmaiRPCG) - 标准 AI-REML
Dtau = score / AI
tau[1] = tau0[1] + Dtau
```

### C++ standalone (当前)
```cpp
// 所有更新都用标准 AI-REML
double Dtau = score / AI;
tau[1] = tau[1] + Dtau;
```

## 随机向量 (Trace 估计)

- R 使用 `rbinom(n, 1, 0.5) * 2 - 1` 生成 Rademacher 向量
- R 保存向量到: `/tmp/random_vectors_seed200.csv`
- C++ 加载该文件使用相同向量

**同步方法**:
```bash
# 1. 先运行 R 保存向量
~/.pixi/bin/pixi run --manifest-path /path/to/SAIGE/pixi.toml Rscript /tmp/test_r_no_qr.R

# 2. 立即运行 C++ 使用同一向量文件
./saige-null -c /tmp/config_y_only.yaml
```

**验证向量是否相同**:
```bash
# 检查文件时间戳
ls -la /tmp/random_vectors_seed200.csv

# 查看向量前几个值
head -3 /tmp/random_vectors_seed200.csv
```

## 已完成的修改

### 1. 保守更新算法 (glmm.cpp)
C++ 现在使用与 R 相同的两阶段更新:
- 迭代 0: `tau_new = tau_old + tau_old² × score / n` (保守)
- 迭代 1+: `tau_new = tau_old + score / AI` (标准 AI-REML)

### 2. 跳过第一次收敛检查 (glmm.cpp)
R 在保守更新后不检查收敛，直接进入标准 AI-REML 循环。

## 当前状态

### 第一次迭代对比 (已匹配)
| 指标 | R | C++ |
|------|---|-----|
| tau_after | 0.49873 | 0.49887 |

差异 0.00014，由 Trace 随机估计差异导致。

### 最终收敛值差异
| 版本 | 最终 tau |
|------|----------|
| R | 0 |
| C++ | 0.125 |

差异原因：随机 Trace 估计使用不同向量，导致 score 符号在后续迭代相反。

## 待办
- [ ] 同步 R 和 C++ 使用完全相同的随机向量
- [ ] 验证使用相同向量后结果是否一致
