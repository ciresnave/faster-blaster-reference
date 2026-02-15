# Phase 2 Week 1 - Benchmark Framework Implementation

**Date**: January 15, 2026  
**Phase**: 2 - Performance Optimization & Benchmarking  
**Week**: 1 of 4  
**Status**: STARTING

---

## Objectives

Establish comprehensive performance benchmarking infrastructure for all BLAS operation levels:
- [ ] Create Level 1 benchmark harness (vector operations)
- [ ] Create Level 2 benchmark harness (matrix-vector operations)
- [ ] Create Level 3 benchmark harness (matrix-matrix operations)
- [ ] Develop automated benchmark runner
- [ ] Capture and analyze baseline performance

**Success Metric**: Baseline performance data collected for all 60 BLAS operations across multiple problem sizes

---

## Benchmark Architecture

### Harness Components

#### 1. Benchmark Infrastructure (`benchmarks/benchmark_utils.h`)
```c
// Timer utilities
typedef struct {
    double start_time;
    double end_time;
    double elapsed_ms;
} BenchmarkResult;

// Statistics
typedef struct {
    double* samples;
    int count;
    double mean;
    double stddev;
    double min;
    double max;
} BenchmarkStats;

// Utility functions
BenchmarkResult benchmark_operation(const char* name, 
                                     void (*func)(void*), 
                                     void* args);
BenchmarkStats calculate_stats(double* samples, int count);
void print_benchmark_report(BenchmarkStats* stats, 
                            const char* operation);
```

#### 2. Memory Allocation & Initialization
- Pre-allocate buffers to avoid allocation overhead
- Initialize with known patterns (not zeros) to avoid false cache hits
- Warm caches before measurement
- Align buffers on cache-line boundaries (64 bytes)

#### 3. Timing Methodology
- Use high-resolution timer (nanosecond precision)
- Run each benchmark 10-50 times to collect statistics
- Discard first 1-2 runs (cache cold)
- Calculate mean, stddev, min, max
- Report 95th percentile for consistent results

---

## Level 1 Benchmark Specification

### Target Operations (44 total)
- **AXPY** (saxpy, daxpy, caxpy, zaxpy)
- **COPY** (scopy, dcopy, ccopy, zcopy)
- **DOT** (sdot, ddot, cdotc, cdotu, zdotc, zdotu)
- **NRM2** (snrm2, dnrm2, cnrm2, znrm2)
- **ASUM** (sasum, dasum, scasum, dzasum)
- **SCAL** (sscal, dscal, cscal, zscal)
- **SWAP** (sswap, dswap, cswap, zswap)
- **ROT** (srot, drot, srotm, drotm)
- **ROTG** (srotg, drotg, crotg, zrotg, srotmg, drotmg)

### Problem Sizes
```
Small:    n = 100, 1K, 10K
Medium:   n = 100K, 1M
Large:    n = 10M, 100M
```

### Measurements Per Operation
```
For each (operation, precision, size):
  - 10 warm-up runs (not counted)
  - 50 measured runs
  - Collect: execution time (ns), GFLOPS, throughput (GB/s)
  - Calculate: mean, stddev, 95th percentile
  - Report: min/max times, outlier detection
```

### Key Metrics
- **Throughput (GFLOPS)**: Floating-point operations per second
- **Latency (ns)**: Time from call to completion
- **Memory BW (GB/s)**: Data moved per second
- **Efficiency**: Actual GFLOPS / Peak GFLOPS

### File: `benchmarks/blas_l1_benchmark.c`

```c
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "blas_reference.h"
#include "benchmark_utils.h"

// Level 1 operation wrappers
typedef void (*blas_l1_op_float)(int, float*, float*, float*, float);
typedef double (*blas_l1_dot_float)(int, float*, float*);

// Benchmark configurations
typedef struct {
    int size;
    int iterations;
    int warmup;
} BenchmarkConfig;

// Run benchmarks for all Level 1 operations
void benchmark_axpy_operations(void);
void benchmark_copy_operations(void);
void benchmark_dot_operations(void);
void benchmark_nrm2_operations(void);
void benchmark_asum_operations(void);
void benchmark_scal_operations(void);
void benchmark_swap_operations(void);
void benchmark_rot_operations(void);

int main(int argc, char* argv[]) {
    printf("=== BLAS Level 1 Performance Benchmark ===\n\n");
    
    benchmark_axpy_operations();
    benchmark_copy_operations();
    benchmark_dot_operations();
    benchmark_nrm2_operations();
    benchmark_asum_operations();
    benchmark_scal_operations();
    benchmark_swap_operations();
    benchmark_rot_operations();
    
    printf("\n=== Benchmark Complete ===\n");
    return 0;
}
```

---

## Level 2 Benchmark Specification

### Target Operations (8 real-precision)
- **GEMV** (sgemv, dgemv) - General matrix-vector
- **SYMV** (ssymv, dsymv) - Symmetric matrix-vector
- **TRMV** (strmv, dtrmv) - Triangular matrix-vector
- **TRSV** (strsv, dtrsv) - Triangular solve

### Problem Sizes (Square Matrices)
```
Small:    m=n = 256, 512
Medium:   m=n = 1024, 2048
Large:    m=n = 4096, 8192
```

### Measurements Per Operation
```
For each (operation, precision, size):
  - 5-10 warm-up runs
  - 20-50 measured runs
  - Collect: execution time (ms), GFLOPS
  - Memory: ~n² × 8 bytes (for double precision)
  - Calculate statistics and report
```

### Key Metrics
- **GFLOPS**: ~2n² operations for GEMV, varies by operation
- **Memory BW (GB/s)**: Data transferred / execution time
- **Efficiency**: Actual GFLOPS / Peak GFLOPS
- **Scaling**: Performance vs matrix size

### File: `benchmarks/blas_l2_benchmark.c`

---

## Level 3 Benchmark Specification

### Target Operations (8 real-precision)
- **GEMM** (sgemm, dgemm) - General matrix-matrix
- **SYMM** (ssymm, dsymm) - Symmetric matrix-matrix
- **TRMM** (strmm, dtrmm) - Triangular matrix-matrix
- **TRSM** (strsm, dtrsm) - Triangular solve

### Problem Sizes (Square Matrices)
```
Small:    m=n=k = 256, 512
Medium:   m=n=k = 1024, 2048
Large:    m=n=k = 4096
XLarge:   m=n=k = 8192
```

### Measurements Per Operation
```
For each (operation, precision, size):
  - 2-5 warm-up runs
  - 10-30 measured runs (fewer for large sizes)
  - Collect: execution time (ms), GFLOPS
  - Memory: ~3×n² × 8 bytes (matrices A, B, C)
  - Calculate statistics
```

### Key Metrics
- **GFLOPS**: 2n³ operations for GEMM (standard benchmark metric)
- **Memory BW**: ~24n² bytes for 2n³ operations
- **Roofline Analysis**: Compare to peak BW and compute
- **Scaling**: Single vs multi-threaded performance

### File: `benchmarks/blas_l3_benchmark.c`

---

## Benchmark Runner Script

### File: `benchmarks/run_benchmarks.sh` (or `.ps1` for Windows)

```powershell
# PowerShell version for Windows
$BenchmarkDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$BuildDir = Join-Path $BenchmarkDir "..\build"
$BinDir = Join-Path $BuildDir "Release"

# Build benchmarks
Write-Host "Building benchmarks..." -ForegroundColor Cyan
cd $BuildDir
cmake --build . --config Release --target blas_l1_benchmark
cmake --build . --config Release --target blas_l2_benchmark
cmake --build . --config Release --target blas_l3_benchmark

# Run benchmarks with output capture
$Timestamp = Get-Date -Format "yyyyMMdd_HHmmss"
$OutputDir = Join-Path $BenchmarkDir "results_$Timestamp"
New-Item -ItemType Directory -Path $OutputDir -Force | Out-Null

Write-Host "`nRunning Level 1 benchmarks..." -ForegroundColor Green
& "$BinDir/blas_l1_benchmark.exe" | Tee-Object -FilePath "$OutputDir/blas_l1.txt"

Write-Host "`nRunning Level 2 benchmarks..." -ForegroundColor Green
& "$BinDir/blas_l2_benchmark.exe" | Tee-Object -FilePath "$OutputDir/blas_l2.txt"

Write-Host "`nRunning Level 3 benchmarks..." -ForegroundColor Green
& "$BinDir/blas_l3_benchmark.exe" | Tee-Object -FilePath "$OutputDir/blas_l3.txt"

Write-Host "`nBenchmark results saved to: $OutputDir" -ForegroundColor Cyan
```

---

## CMakeLists.txt Integration

### Add to Main CMakeLists.txt

```cmake
# ============================================================================
# Phase 2: Benchmarking Infrastructure
# ============================================================================

# Benchmark utilities header
set(BENCHMARK_HEADERS
    ${CMAKE_SOURCE_DIR}/benchmarks/benchmark_utils.h
)

# Level 1 Benchmark
add_executable(blas_l1_benchmark
    benchmarks/blas_l1_benchmark.c
    ${BENCHMARK_HEADERS}
)
target_include_directories(blas_l1_benchmark PRIVATE 
    ${CMAKE_SOURCE_DIR}/include
    ${CMAKE_SOURCE_DIR}/benchmarks
)
target_link_libraries(blas_l1_benchmark blas_lapack_reference m)

# Level 2 Benchmark
add_executable(blas_l2_benchmark
    benchmarks/blas_l2_benchmark.c
    ${BENCHMARK_HEADERS}
)
target_include_directories(blas_l2_benchmark PRIVATE 
    ${CMAKE_SOURCE_DIR}/include
    ${CMAKE_SOURCE_DIR}/benchmarks
)
target_link_libraries(blas_l2_benchmark blas_lapack_reference m)

# Level 3 Benchmark
add_executable(blas_l3_benchmark
    benchmarks/blas_l3_benchmark.c
    ${BENCHMARK_HEADERS}
)
target_include_directories(blas_l3_benchmark PRIVATE 
    ${CMAKE_SOURCE_DIR}/include
    ${CMAKE_SOURCE_DIR}/benchmarks
)
target_link_libraries(blas_l3_benchmark blas_lapack_reference m)

# Benchmark group target
add_custom_target(blas_benchmarks DEPENDS 
    blas_l1_benchmark 
    blas_l2_benchmark 
    blas_l3_benchmark
)
```

---

## Deliverables Checklist

### Code Files to Create
- [ ] `benchmarks/benchmark_utils.h` - Benchmark infrastructure
- [ ] `benchmarks/blas_l1_benchmark.c` - Level 1 harness
- [ ] `benchmarks/blas_l2_benchmark.c` - Level 2 harness
- [ ] `benchmarks/blas_l3_benchmark.c` - Level 3 harness
- [ ] `benchmarks/run_benchmarks.sh` or `.ps1` - Runner script

### CMakeLists.txt Updates
- [ ] Add benchmark target definitions
- [ ] Add benchmark group target
- [ ] Ensure proper include paths
- [ ] Verify linking to blas_lapack_reference

### Documentation
- [ ] Create benchmark methodology document
- [ ] Document expected GFLOPS ranges
- [ ] Create template for results reporting
- [ ] Add to project README

### Execution & Results
- [ ] Compile all benchmarks successfully
- [ ] Run Level 1 benchmarks, capture results
- [ ] Run Level 2 benchmarks, capture results
- [ ] Run Level 3 benchmarks, capture results
- [ ] Generate `PHASE2_WEEK1_BENCHMARK_RESULTS.md`

---

## Performance Expectations (Baseline)

### Level 1 Operations (Netlib Reference)

| Operation | Precision | Size | Expected GFLOPS | Typical BW |
| --------- | --------- | ---- | --------------- | ---------- |
| AXPY      | float     | 1M   | 0.5-1.5         | 1-3 GB/s   |
| AXPY      | double    | 1M   | 0.4-1.2         | 1-3 GB/s   |
| DOT       | float     | 1M   | 0.3-0.8         | 0.5-2 GB/s |
| NRM2      | double    | 1M   | 0.2-0.6         | 0.5-2 GB/s |

*Note: Netlib is reference code, not optimized. Results on Zen4 @ 5.5GHz with L3 cache enabled.*

### Level 2 Operations

| Operation | Precision | Size | Expected GFLOPS |
| --------- | --------- | ---- | --------------- |
| GEMV      | double    | 1024 | 1-3             |
| GEMV      | double    | 4096 | 2-5             |
| SYMV      | double    | 2048 | 1-4             |

*Depends heavily on cache utilization and vectorization.*

### Level 3 Operations

| Operation | Precision | Size | Expected GFLOPS |
| --------- | --------- | ---- | --------------- |
| GEMM      | double    | 1024 | 5-15            |
| GEMM      | double    | 4096 | 10-30           |
| SYMM      | double    | 2048 | 3-10            |

*Matrix-matrix has better compute intensity; higher GFLOPS expected.*

---

## Challenges & Mitigation

### Challenge 1: Cache Effects
- **Problem**: Results highly variable depending on cache state
- **Mitigation**: Warm cache, run multiple iterations, report percentiles

### Challenge 2: System Noise
- **Problem**: Other processes interfere with measurements
- **Mitigation**: Pin threads, disable Turbo Boost, use dedicated machine if possible

### Challenge 3: Compiler Optimization
- **Problem**: Compiler may over-optimize and eliminate work
- **Mitigation**: Use volatile, inline assembly if needed; verify FLOPS are real

### Challenge 4: Memory Bandwidth Saturation
- **Problem**: Large operations limited by memory BW, not compute
- **Mitigation**: Report both GFLOPS and GB/s; understand problem size limits

---

## Next Steps After Week 1

Once baseline benchmarks are complete:
1. **Compare C23 vs baseline** - Modify one operation to remove decorators, benchmark
2. **Analyze compiler output** - Check assembly to verify optimizations applied
3. **Profile with perf** - Identify cache misses, branch mispredictions
4. **Create comparison plots** - Visualize performance across operation types and sizes
5. **Document findings** - Prepare PHASE2_WEEK1_BENCHMARK_RESULTS.md

---

**Status**: Phase 2 Week 1 - Ready to implement benchmark infrastructure ✅
