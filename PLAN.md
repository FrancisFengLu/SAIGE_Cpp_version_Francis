# 一次迭代比较计划

## 目标
比较 R 和 C++ 在一次 AI-REML 迭代后的中间值，找出差异来源。

## 测试条件
- **数据**: 10k markers, 1000 samples
- **随机向量**: 相同 (seed 200, 已验证一致)
- **初始值**: tau = (1.0, 0.5)

## 需要比较的值 (每次迭代)

### 1. GetTrace 输出
- `trace[0]` (tr(P'GRMP') 相关)
- `trace[1]` (tr(P'GRMP'GRMP') 相关)
- `traceCV` (trace 的变异系数)

### 2. AI-REML 更新
- `AI` 矩阵 (2×2 Average Information matrix)
- `score` 向量 (梯度)
- `Dtau` (参数更新量 = AI^{-1} * score)
- `new_tau` (更新后的 tau)

### 3. 收敛判断
- `rel_change` (相对变化)

## 代码修改位置

### C++ (SAIGE_step1_fast.cpp)
函数: `fitGLMMAIREML_binary_step1()`
在每次迭代开始和结束添加输出

### R (SAIGE_fitGLMM_fast.cpp)
函数: `fitGLMMAIREML_binary_step1()`
同样位置添加输出

## 运行命令

### C++
```bash
cd /Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/Jan_13_work/iteration_test/cpp_code
make clean && make
./saige-null -c /tmp/config_10k.yaml 2>&1 | tee /tmp/cpp_iteration_output.txt
```

### R (pixi)
```bash
~/.pixi/bin/pixi run --manifest-path /Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/SAIGE/pixi.toml \
  Rscript /Users/francis/Desktop/Zhou_lab/SAIGE_gene_pixi/Jan_13_work/iteration_test/R_code/test_one_iteration.R \
  2>&1 | tee /tmp/R_iteration_output.txt
```

## 预期结果
如果随机向量相同但结果不同，问题可能在于：
1. AI 矩阵计算
2. 矩阵求逆
3. Score 向量计算
4. Step halving 逻辑
5. 浮点精度

## 日期
2025-01-13
