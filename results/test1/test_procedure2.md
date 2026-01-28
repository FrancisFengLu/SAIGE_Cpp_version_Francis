# R vs C++ SAIGE 调试记录 - Session 2

## 目标
验证 R 和 C++ 使用相同的随机向量时，tau 结果是否一致。

---

## 1. 随机向量同步

### R 保存随机向量
- **文件位置**: `/tmp/random_vectors_seed200.csv`
- **格式**: CSV，30行（30个向量），每行1000个值（+1或-1）
- **生成方式**: R SAIGE 内部 `set.seed(200)` 后生成 Rademacher 向量

### C++ 加载随机向量
- **代码位置**: `/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/Jan_13_work/iteration_test/cpp_code/SAIGE_step1_fast.cpp`
- **行号**: 5370
```cpp
load_vectors_from_csv("/tmp/random_vectors_seed200.csv");
```

### 加载函数
- **行号**: 5300-5330
```cpp
static void load_vectors_from_csv(const std::string& filepath) {
  std::ifstream file(filepath);
  // ... 解析CSV，跳过header，加载到 preloaded_vectors
  preloaded_vector_idx = 0;
  use_preloaded_vectors = true;
}
```

---

## 2. 测试配置

### R 测试脚本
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
  isCovariateTransform = FALSE
)
```

**运行命令**:
```bash
cd /Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE
~/.pixi/bin/pixi run Rscript /tmp/test_r_no_qr.R 2>&1 | tee /tmp/r_no_qr_fresh.txt
```

### C++ 测试配置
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
  covar_cols: []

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

---

## 3. getAIScore 输入对比

### 验证命令
```bash
# R
grep -E "getCoefficients.*INPUT|Yvec\[0:5\]|wVec\[0:5\]" /tmp/r_no_qr_fresh.txt

# C++
./saige-null -c /tmp/config_y_only.yaml 2>&1 | grep -E "getCoefficients.*INPUT|Yvec\[0:5\]|wVec\[0:5\]"
```

### 结果 (Iteration 1, tau=[1, 0.5])

| 输入 | R | C++ | 匹配? |
|------|---|-----|-------|
| Yvec[0:5] | -3.32829 (all same) | -3.32828 (all same) | ✅ |
| wVec[0:5] | 0.088396 (all same) | 0.0883968 (all same) | ✅ |
| \|Yvec\| | 127.434 | 127.433 | ✅ |
| \|wVec\| | 2.79534 | 2.79535 | ✅ |

**结论**: getAIScore 输入完全匹配！

---

## 4. getAIScore 输出对比

### 验证命令
```bash
# R
grep -E "YPAPY|Trace|AI:" /tmp/r_no_qr_fresh.txt

# C++
./saige-null -c /tmp/config_y_only.yaml 2>&1 | grep -E "YPAPY|Trace|AI:"
```

### 结果

| 输出 | R | C++ | 差异 |
|------|---|-----|------|
| YPAPY | 76.3508 | 76.3792 | 0.03 ✅ |
| **Trace** | **81.4446** | **80.8991** | **0.55** ⚠️ |
| **AI** | **13.7847** | **11.2961** | **2.5** ⚠️ |

**结论**: YPAPY 匹配，但 Trace 和 AI 显著不同！

---

## 5. GRM 对角线对比

### 输出文件
- **R**: `/tmp/r_grm_diag.txt` (由 R SAIGE 内部写入)
- **C++**: `/tmp/cpp_y_only.grm_diag.txt`

### 对比命令
```bash
paste /tmp/r_grm_diag.txt /tmp/cpp_y_only.grm_diag.txt | head -20 | \
  awk '{diff=$1-$2; printf "Sample %d: R=%.6f C++=%.6f diff=%.6f\n", NR-1, $1, $2, diff}'
```

### 结果

| Sample | R | C++ | Diff |
|--------|---|-----|------|
| **0** | **0.269180** | **1.001143** | **-0.731963** ⚠️ |
| 1 | 1.086520 | 1.086521 | -0.000001 ✅ |
| 2 | 1.030220 | 1.030216 | 0.000004 ✅ |
| 3 | 1.059030 | 1.059026 | 0.000004 ✅ |
| 4 | 1.004380 | 1.004380 | 0.000000 ✅ |

**关键发现**: 只有 Sample 0 的 GRM 对角线显著不同，其他样本完全匹配！

### R 原始对角线值
```
GRM_diag (before /M) [0:5]: 2597.59 10484.9 9941.58 10219.6 9692.27
GRM_diag (after /M) [0:5]: 0.26918 1.08652 1.03022 1.05903 1.00438
```

Sample 0 的原始值 (2597.59) 只有其他样本 (~10000) 的 1/4，说明 R 认为 Sample 0 有很多基因型为 0（均值填补后的标准化值）。

---

## 6. 代码位置

### R SAIGE 源码
**文件**: `/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE/src/SAIGE_fitGLMM_fast.cpp`

#### GRM 对角线计算
- **函数**: `Get_Diagof_StdGeno()` (行 644-687)
```cpp
arma::fvec * Get_Diagof_StdGeno(){
    arma::fvec * temp = &m_OneSNP_StdGeno;
    if(size(m_DiagStd)[0] != Nnomissing){
        m_DiagStd.zeros(Nnomissing);
        for(size_t i=0; i< numberofMarkerswithMAFge_minMAFtoConstructGRM; i++){
            Get_OneSNP_StdGeno(i, temp);
            m_DiagStd = m_DiagStd + (*temp) % (*temp);  // 累加平方
        }
    }
    return & m_DiagStd;
}
```

#### 标准化基因型获取
- **函数**: `Get_OneSNP_StdGeno()` (行 561-640)
- 从 PLINK bed 文件读取，4个样本/字节
- 使用 `stdGenoLookUpArr(2-(a+b))` 查表获取标准化值

#### GRM 对角线写入文件
- **行 5511-5518**:
```cpp
arma::fvec* diagPtr = geno.Get_Diagof_StdGeno();
int M = geno.getnumberofMarkerswithMAFge_minMAFtoConstructGRM();
std::ofstream outfile("/tmp/r_grm_diag.txt");
for (size_t i = 0; i < diagPtr->n_elem; i++) {
    outfile << (*diagPtr)(i) / M << "\n";
}
```

### C++ Standalone 源码
**文件**: `/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/Jan_13_work/iteration_test/cpp_code/SAIGE_step1_fast.cpp`

#### GRM 对角线计算
- **函数**: `Get_Diagof_StdGeno()` (行 660-699)
- 代码与 R SAIGE 完全相同

#### 随机向量加载
- **函数**: `load_vectors_from_csv()` (行 5300-5330)
- **调用点**: 行 5370

---

## 7. 表型文件差异

### R 使用
- **文件**: `input/pheno_1000samples.txt`
- **列**: y, x1, x2, IID
- **样本顺序**: 1a1, 1a2, 1a3, ...

### C++ 使用
- **文件**: `/tmp/pheno_y_only.txt`
- **列**: y, IID
- **样本顺序**: 1a1, 1a2, 1a3, ...

**注意**: 样本 IID 顺序相同，但 R 文件包含协变量列。

---

## 8. 待解决问题

### 问题 1: Sample 0 GRM 对角线差异
- R: 0.269180
- C++: 1.001143
- **可能原因**: 
  1. 样本索引映射不同
  2. R 对 Sample 0 有特殊处理
  3. indicatorWithPheno 向量差异

### 问题 2: Trace 和 AI 差异
- 由 GRM 对角线差异导致
- GRM*u 计算受影响

---

## 9. 下一步

1. [ ] 调查为什么 R 的 Sample 0 GRM 对角线原始值只有 2597.59
2. [ ] 检查 R 和 C++ 的样本索引映射是否一致
3. [ ] 在 C++ 中用 R 的 GRM 对角线值测试 tau 是否匹配
