# Phase 2 Week 1 - START HERE 🚀

**Date**: January 15, 2026  
**Status**: Ready to Begin  
**Estimated Duration**: 2-4 hours

---

## What You're About to Do

You're implementing **benchmark harnesses** to measure performance of your 60 newly-decorated BLAS operations. This will validate that your Phase 1 C23 decorators actually improve performance.

---

## Prerequisites

- ✅ Phase 1 complete (60 BLAS operations decorated)
- ✅ Clang 18.1.8 installed
- ✅ CMake and Ninja available
- ✅ C23 compilation verified

**If you have all these**, proceed below. Otherwise, review Phase 1 work first.

---

## Quick Path (Copy-Paste Ready)

### Step 1: Create Directory
```powershell
cd c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference
New-Item -ItemType Directory -Path benchmarks -Force
```

### Step 2: Create 4 Files

**File 1**: `benchmarks/benchmark_utils.h`

Copy the complete code from [PHASE2_QUICK_REFERENCE.md](PHASE2_QUICK_REFERENCE.md#step-1-create-benchmark-infrastructure-header)

**File 2**: `benchmarks/blas_l1_benchmark.c`

Copy the complete code from [PHASE2_QUICK_REFERENCE.md](PHASE2_QUICK_REFERENCE.md#step-2-create-level-1-benchmark)

**File 3**: `benchmarks/blas_l2_benchmark.c`

Copy the complete code from [PHASE2_QUICK_REFERENCE.md](PHASE2_QUICK_REFERENCE.md#step-3-create-level-2-benchmark-skeleton)

**File 4**: `benchmarks/blas_l3_benchmark.c`

Copy the complete code from [PHASE2_QUICK_REFERENCE.md](PHASE2_QUICK_REFERENCE.md#step-4-create-level-3-benchmark-skeleton)

### Step 3: Update CMakeLists.txt

Add this to the end of `CMakeLists.txt`:

```cmake
# ============================================================================
# Phase 2: Benchmarking Infrastructure
# ============================================================================

# Benchmark targets
add_executable(blas_l1_benchmark benchmarks/blas_l1_benchmark.c)
target_include_directories(blas_l1_benchmark PRIVATE 
    ${CMAKE_SOURCE_DIR}/include
    ${CMAKE_SOURCE_DIR}/benchmarks
)
target_link_libraries(blas_l1_benchmark blas_lapack_reference m)

add_executable(blas_l2_benchmark benchmarks/blas_l2_benchmark.c)
target_include_directories(blas_l2_benchmark PRIVATE 
    ${CMAKE_SOURCE_DIR}/include
    ${CMAKE_SOURCE_DIR}/benchmarks
)
target_link_libraries(blas_l2_benchmark blas_lapack_reference m)

add_executable(blas_l3_benchmark benchmarks/blas_l3_benchmark.c)
target_include_directories(blas_l3_benchmark PRIVATE 
    ${CMAKE_SOURCE_DIR}/include
    ${CMAKE_SOURCE_DIR}/benchmarks
)
target_link_libraries(blas_l3_benchmark blas_lapack_reference m)
```

### Step 4: Build

```powershell
cd build
cmake --build . --config Release --target blas_l1_benchmark
cmake --build . --config Release --target blas_l2_benchmark
cmake --build . --config Release --target blas_l3_benchmark
```

### Step 5: Run Benchmarks

```powershell
Write-Host "Running Level 1 benchmarks..." -ForegroundColor Green
.\Release\blas_l1_benchmark.exe | Tee-Object -FilePath ..\results_l1.txt

Write-Host "Running Level 2 benchmarks..." -ForegroundColor Green
.\Release\blas_l2_benchmark.exe | Tee-Object -FilePath ..\results_l2.txt

Write-Host "Running Level 3 benchmarks..." -ForegroundColor Green
.\Release\blas_l3_benchmark.exe | Tee-Object -FilePath ..\results_l3.txt

Write-Host "`nBenchmark complete! Results saved." -ForegroundColor Cyan
```

### Step 6: Review Results

```powershell
# Look at the output
cat ..\results_l1.txt
cat ..\results_l2.txt
cat ..\results_l3.txt
```

---

## What Each File Does

### `benchmark_utils.h`
Provides utilities for:
- High-resolution timing (millisecond precision)
- Statistics calculation (mean, stddev, min, max, percentiles)
- Sorting for percentile calculations

### `blas_l1_benchmark.c`
Benchmarks vector operations:
- SAXPY at sizes: 100, 1K, 10K, 100K, 1M
- Measures throughput (GFLOPS)
- 10 warm-up runs + 50 measured runs

### `blas_l2_benchmark.c`
Benchmarks matrix-vector operations:
- DGEMV at matrix sizes: 256×256 to 4096×4096
- Measures GFLOPS and memory bandwidth
- 5 warm-up + 20 measured runs

### `blas_l3_benchmark.c`
Benchmarks matrix-matrix operations:
- DGEMM at matrix sizes: 256×256 to 2048×2048
- Measures GFLOPS and efficiency
- 3 warm-up + 10 measured runs

---

## Expected Output

You should see something like:

```
=== BLAS Level 1 Benchmark ===

SAXPY (n=100): 0.023 ms ± 0.004 (min=0.019, max=0.035, p95=0.029)
  Throughput: 0.87 GFLOPS

SAXPY (n=1000): 0.145 ms ± 0.012 (min=0.132, max=0.171, p95=0.162)
  Throughput: 0.83 GFLOPS

SAXPY (n=10000): 1.234 ms ± 0.089 (min=1.145, max=1.456, p95=1.389)
  Throughput: 0.81 GFLOPS

Benchmark complete.
```

---

## Troubleshooting

### "Cannot find blas_reference.h"
**Solution**: Make sure include path is correct in target_include_directories()

### "Linking errors with saxpy_"
**Solution**: Check that your blas_lapack_reference library includes FORTRAN wrappers

### "Results seem too low"
**Solution**: This is normal for reference Netlib code. The point is baseline measurement.

### "Build fails"
**Solution**: Check CMakeLists.txt syntax, verify paths exist

---

## Next: Create Results Report

Once benchmarks run successfully:

1. Create file: `PHASE2_WEEK1_BENCHMARK_RESULTS.md`
2. Document your baseline measurements
3. Analyze performance across operation levels
4. Note any interesting patterns

---

## Success Criteria

✅ Week 1 Complete when:
- [x] Benchmark files created (4 files)
- [x] CMakeLists.txt updated
- [x] All benchmarks compile
- [x] All benchmarks run without errors
- [x] Results captured in files
- [x] Baseline metrics documented

---

## Estimated Effort Breakdown

| Task                     | Time            |
| ------------------------ | --------------- |
| Create 4 benchmark files | 30 min          |
| Update CMakeLists.txt    | 5 min           |
| Build benchmarks         | 5-10 min        |
| Run benchmarks           | 10-30 min       |
| Analyze results          | 30 min          |
| **Total**                | **1.5-2 hours** |

---

## Key Metrics to Track

- **SAXPY throughput** at different sizes (L1 memory behavior)
- **GEMV scaling** with matrix size (L2 memory behavior)
- **GEMM efficiency** at different sizes (compute-bound vs memory-bound)
- **Variability** between runs (noise level)

---

## After Week 1

Once benchmarks complete:

**Week 2**: Convert 40 complex-precision operations  
**Week 3**: Add restrict qualifiers and alignment hints  
**Week 4**: Benchmark vs. commercial BLAS libraries  

---

## Questions?

Refer to:
- [PHASE2_WEEK1_PLAN.md](PHASE2_WEEK1_PLAN.md) - Detailed design
- [PHASE2_QUICK_REFERENCE.md](PHASE2_QUICK_REFERENCE.md) - Complete code
- [PROJECT_STATUS.md](PROJECT_STATUS.md) - Context

---

## Ready?

**Execute the 6 steps above** and you'll have Phase 2 Week 1 complete! 🚀

---

**Estimated Start Time**: Now  
**Estimated Completion**: 2-4 hours  
**Next Milestone**: Phase 2 Week 1 Results Report ✅

