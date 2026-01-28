# R vs C++ 一次迭代比较结果

## 测试条件
- 数据: 10k markers, 1000 samples
- 初始 tau: [1, 0.5]
- 随机向量: seed 200 (已验证完全一致)

## 关键发现

### 问题 1: 初始化流程不同

**R 版本流程:**
1. 先做一次 GetTrace 和 tau 更新 (tau: 0.5 → 0.498817)
2. 然后进入主迭代循环

**C++ 版本流程:**
1. 直接进入迭代循环
2. 第一次迭代使用 tau = 0.5

### 问题 2: Trace 值差异巨大！

| 版本 | tau | YPAPY | Trace | score | AI |
|------|-----|-------|-------|-------|-----|
| R (第一次更新) | 0.5→0.498817 | - | - | - | - |
| R (迭代1) | 0.498817 | 76.68 | **81.40** | -4.72 | 13.96 |
| C++ (迭代0) | 0.5 | 75.74 | **127.49** | -51.75 | 14.20 |

**Trace 差异: 81.40 vs 127.49 - 差距约 56%！**

### 问题 3: 导致的后续差异

由于 Trace 不同，score = YPAPY - Trace 完全不同：
- R score: -4.72
- C++ score: -51.75

导致 Dtau 不同：
- R Dtau: -0.338
- C++ Dtau: -3.64

导致 step halving 行为不同：
- R: step = 1 (tau 保持正)
- C++: step = 0.125 (tau 接近负需要 halving)

## 根本原因分析

**Trace 值差异是根本原因！**

可能的原因：
1. **GRM 计算差异** - C++ 和 R 使用的 GRM 矩阵不同
2. **PCG 求解差异** - getCrossprodMatAndKin 实现不同
3. **矩阵运算精度** - Armadillo vs R 的 BLAS/LAPACK

## 下一步

1. 比较 GRM 矩阵
2. 比较单个 trace 向量的中间计算值
3. 比较 getCrossprodMatAndKin 的输出

## 原始输出

### C++ 迭代 0
```
========== C++ ITERATION 0 ==========
tau_before_update: [1, 0.5]
YPAPY: 75.7417
Trace: 127.492
score (YPAPY - Trace): -51.7504
AI: 14.2045
Dtau (score/AI): -3.64325
step: 0.125
tau1_new: 0.0445941
alpha: [-1.90271, 0.558771, 0.590178]
tau_after_update: [1, 0.0445941]
rc_tau: 0.806608 (converge if < 0.02)
```

### R (pixi) 迭代 1
```
========== R (pixi) ITERATION ==========
tau_before_update: [1, 0.498817]
YPAPY: 76.6804
Trace: 81.4003
score (YPAPY - Trace): -4.71988
AI: 13.9626
Dtau (score/AI): -0.338038
step: 1
tau_after_update: [1, 0.160778]
```

## 最终结果

| 版本 | tau2 |
|------|------|
| R (pixi) | 0 |
| C++ | 0.347256 |

## 日期
2025-01-13
