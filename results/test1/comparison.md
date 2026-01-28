# R vs C++ Comparison - Test 1

## Test Conditions
- **Data**: 10k markers, 1000 samples
- **Initial tau**: (1.0, 0.5)
- **Date**: 2025-01-13

## Key Differences Found

### 1. Markers Used for GRM
| Version | Markers with MAF >= 0.01 |
|---------|--------------------------|
| C++     | 9588                     |
| R       | 8737                     |

**This is a significant difference!** The C++ version uses more markers.

### 2. getAIScore Input Values (First Iteration)

| Variable | C++ | R | Ratio (C++/R) |
|----------|-----|---|---------------|
| **\|Y\| (norm)** | 247.585 | 114.17 | **2.17x** |
| **\|w\| (norm)** | 5.167 | 2.855 | **1.81x** |
| \|Sigma_iY\| (norm) | 13.64 | 10.95 | 1.25x |
| \|Sigma_iX\| (frobenius) | 7.58 | 2.80 | **2.71x** |
| \|cov\| (frobenius) | 0.039 | 0.011 | **3.5x** |
| \|PY\| (norm) | 9.15 | 9.06 | 1.01x |
| \|APY\| (norm) | 11.72 | 11.95 | 0.98x |
| YPAPY | 75.74 | 76.17 | 0.99x |

### 3. Y Vector (First 5 Values)
| Version | Y[0] | Y[1] | Y[2] | Y[3] | Y[4] |
|---------|------|------|------|------|------|
| C++ | -4.455 | -3.454 | -2.648 | -2.006 | -4.103 |
| R   | -3.310 | -3.439 | -3.467 | -3.486 | -3.320 |

### 4. W Vector (First 5 Values)
| Version | w[0] | w[1] | w[2] | w[3] | w[4] |
|---------|------|------|------|------|------|
| C++ | 0.0306 | 0.0788 | 0.158 | 0.249 | 0.0429 |
| R   | 0.0899 | 0.0800 | 0.0779 | 0.0766 | 0.0891 |

### 5. GetTrace (First Vector)
| Variable | C++ | R | Ratio |
|----------|-----|---|-------|
| \|Au\| (norm) | 44.04 | 44.05 | ~1.0 |
| **\|Pu\| (norm)** | 4.72 | 2.74 | **1.72x** |
| **dot(Au, Pu)** | 127.6 | 79.82 | **1.60x** |

### 6. Au Vector (First 5 Values)
| Version | Au[0] | Au[1] | Au[2] | Au[3] | Au[4] |
|---------|-------|-------|-------|-------|-------|
| C++ | 2.303 | 1.631 | 2.509 | 2.491 | 1.206 |
| R   | 0.066 | 1.629 | 2.093 | 2.073 | 1.239 |

**Au[0] is very different!** C++: 2.303 vs R: 0.066

### 7. Pu Vector (First 5 Values)
| Version | Pu[0] | Pu[1] | Pu[2] | Pu[3] | Pu[4] |
|---------|-------|-------|-------|-------|-------|
| C++ | 0.0228 | 0.0662 | 0.134 | 0.228 | 0.0367 |
| R   | 0.0880 | 0.0740 | 0.0709 | 0.0697 | 0.0830 |

## Root Cause Analysis

### Primary Issue: Different Number of Markers
- C++ uses 9588 markers, R uses 8737 markers
- This leads to different GRM computation
- The GRM directly affects Au = GRM * u

### Secondary Issue: Y and W Differences
- Y and W are computed in IRLS (Iterative Reweighted Least Squares)
- The large differences (2.17x for Y, 1.81x for w) suggest the IRLS implementation differs
- This could be due to:
  1. Different initial values
  2. Different convergence criteria
  3. Different number of IRLS iterations

### Impact Chain
```
Different markers → Different GRM → Different Au
Different IRLS → Different Y, w → Different Sigma_i → Different Pu
Different Au, Pu → Different Trace → Different tau update
```

## Next Steps
1. Investigate why marker counts differ (MAF/missing rate filtering)
2. Compare IRLS implementation in C++ vs R
3. Ensure same markers are used in both versions
