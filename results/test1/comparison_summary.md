# R vs C++ SAIGE getCoefficients 对比分析

## 测试数据
- 表型文件: pheno_1000samples.txt (y-only version for intercept-only model)
- 基因型文件: plinkforGRM_1000samples_10kMarkers
- 样本数: 1000
- Markers 总数: 10000
- MAF 阈值: 0.01
- Missing rate 阈值: 0.15

## ✅ 已修复的问题

### 1. 基因型编码差异 (已修复)

**问题**: C++ standalone 使用 A2 等位基因计数，R 使用 A1 等位基因计数

**R 版本** (SAIGE_fitGLMM_fast.cpp):
```cpp
// PLINK: 00=hom_A1, 01=missing, 10=het, 11=hom_A2
if(b == 0 && a == 0){
    bufferGeno = 2;  // 00 = hom_A1 → 计数 2 个 A1 等位基因
}else if(b == 1 && a == 1){
    bufferGeno = 0;  // 11 = hom_A2 → 计数 0 个 A1 等位基因
}
```

**C++ standalone 修复后** (与 R 一致):
```cpp
if(b == 0 && a == 0){
    bufferGeno = 2;  // 00 = hom_A1 (has 2 A1 alleles)
}else if(b == 1 && a == 1){
    bufferGeno = 0;  // 11 = hom_A2 (has 0 A1 alleles)
}
```

### 2. indicatorGenoSamplesWithPheno 向量大小 (已修复)

**问题**: C++ 的指示向量只有 design.n 个元素，R 有 N_fam 个元素

**R 版本**:
```R
indicatorGenoSamplesWithPheno = (sampleListwithGeno$IndexGeno %in% dataMerge_sort$IndexGeno)
# 长度 = N_fam (FAM 文件样本数)
```

**C++ 修复后**:
```cpp
indicatorWithPheno.resize(N_fam, false);
for (const auto& id : design.iid) {
    indicatorWithPheno[fam_idx_1based - 1] = true;
}
// 长度 = N_fam (FAM 文件样本数)
```

### 3. Variance Ratio 估计差异 (已确认)

| 版本 | isVarRatio | Markers for GRM |
|------|------------|-----------------|
| R (默认) | true | 8724 (排除 VR markers) |
| R (skipVR=TRUE) | false | 9650 |
| C++ standalone | false | 9650 |

禁用 variance ratio 后，两边 marker 数量完全一致！

### 4. 协变量数量不匹配 (已修复)

**问题**: C++ 不尊重 `covar_cols: []` 配置，读取所有 CSV 列作为协变量

**解决方案**: 使用只有 y 和 IID 列的表型文件

## ✅ 修复后的结果 (2024-01-14)

### 参数匹配

| 参数 | R | C++ | 匹配? |
|------|---|-----|-------|
| 过滤后 Markers | 9650 | 9650 | ✅ |
| Nnomissing | 1000 | 1000 | ✅ |
| MAF 阈值 | 0.01 | 0.01 | ✅ |
| Missing rate 阈值 | 0.15 | 0.15 | ✅ |
| GLM 系数 | -2.2196 | -2.21964 | ✅ |
| p (covariates) | 1 | 1 | ✅ |

### getCoefficients 第一次调用输入对比

| 指标 | R | C++ | 匹配? |
|------|---|-----|-------|
| Y[0:5] | -3.32829 | -3.32828 | ✅ |
| W[0:5] | 0.088396 | 0.0883968 | ✅ |
| \|Y\| | 127.434 | 127.433 | ✅ |
| \|W\| | 2.79534 | 2.79535 | ✅ |
| tau | [1, 0.5] | [1, 0.5] | ✅ |
| Xmat size | 1000x1 | 1000x1 | ✅ |

### R GLMM 迭代过程 (no QR, no VR)

```
Iteration 1: tau = [1, 0.49873]
Iteration 2: tau = [1, 0.13128]
...
Final: tau = [1, 0]
```

## ⚠️ 待解决: tau 更新公式差异

**R SAIGE 使用两个不同的 tau 更新公式:**

1. **第一次更新 (line 345)**:
   ```r
   tau[2] = max(0, tau0[2] + tau0[2]^2 * (YPAPY - Trace)/n)
   ```
   - 计算: tau = 0.5 + 0.5² × (-5)/1000 = **0.49875**

2. **后续更新 (fitglmmaiRPCG)**:
   ```cpp
   Dtau = score / AI
   tauVec(1) = tau0(1) + Dtau
   ```
   - 标准 AI-REML 公式

**C++ standalone 目前使用标准 AI-REML 公式:**
- 第一次: tau = 0.5 + (-4.52)/11.27 ≈ **0.1** (更大的更新)

**解决方案**: C++ 需要实现与 R 相同的两阶段更新策略

## 文件修改记录

1. `/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/Jan_13_work/iteration_test/cpp_code/SAIGE_step1_fast.cpp`
   - 修复了 `Get_OneSNP_Geno_atBeginning` 中的基因型编码

2. `/Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/Jan_13_work/iteration_test/cpp_code/main.cpp`
   - 修复了 `indicatorWithPheno` 向量的大小

## 后续工作

- [ ] 实现 `covar_cols` 配置解析，支持选择性协变量
- [ ] 完成 GLMM 迭代过程对比
- [ ] 验证最终 tau 估计值匹配
