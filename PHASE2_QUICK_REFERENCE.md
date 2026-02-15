# Phase 2 Quick Reference - Command Cheatsheet

**Date**: January 15, 2026  
**Purpose**: Quick reference for Phase 2 Week 1 implementation and testing

---

## Directory Setup

```powershell
# Navigate to project root
cd C:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference

# Create benchmarks directory
New-Item -ItemType Directory -Path benchmarks -Force

# Navigate to build directory
cd build
```

---

## Phase 2 Week 1: Benchmark Framework

### Step 1: Create Benchmark Infrastructure Header

**File**: `benchmarks/benchmark_utils.h`

```c
#ifndef BENCHMARK_UTILS_H
#define BENCHMARK_UTILS_H

#include <time.h>
#include <math.h>

typedef struct {
    double start_time;
    double end_time;
    double elapsed_ms;
} BenchmarkResult;

typedef struct {
    double* samples;
    int count;
    double mean;
    double stddev;
    double min;
    double max;
    double p95;
} BenchmarkStats;

// Get current time in milliseconds
static inline double get_time_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1000.0 + ts.tv_nsec / 1000000.0;
}

// Calculate statistics from samples
void calculate_stats(double* samples, int count, BenchmarkStats* stats) {
    double sum = 0.0, sum_sq = 0.0;
    stats->min = samples[0];
    stats->max = samples[0];
    
    for (int i = 0; i < count; i++) {
        sum += samples[i];
        sum_sq += samples[i] * samples[i];
        if (samples[i] < stats->min) stats->min = samples[i];
        if (samples[i] > stats->max) stats->max = samples[i];
    }
    
    stats->mean = sum / count;
    stats->stddev = sqrt(sum_sq / count - stats->mean * stats->mean);
    
    // Sort for percentile
    for (int i = 0; i < count - 1; i++) {
        for (int j = 0; j < count - i - 1; j++) {
            if (samples[j] > samples[j + 1]) {
                double tmp = samples[j];
                samples[j] = samples[j + 1];
                samples[j + 1] = tmp;
            }
        }
    }
    stats->p95 = samples[(int)(count * 0.95)];
}

#endif
```

### Step 2: Create Level 1 Benchmark

**File**: `benchmarks/blas_l1_benchmark.c`

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "blas_reference.h"
#include "benchmark_utils.h"

#define WARMUP_RUNS 10
#define BENCH_RUNS 50

typedef struct {
    int size;
    double alpha;
    float* x;
    float* y;
    float* z;
} L1BenchArgs;

// SAXPY benchmark wrapper
double benchmark_saxpy(int n, int runs) {
    float* x = (float*)malloc(n * sizeof(float));
    float* y = (float*)malloc(n * sizeof(float));
    double* samples = (double*)malloc(runs * sizeof(double));
    
    // Initialize
    for (int i = 0; i < n; i++) {
        x[i] = 1.0f + (float)i / n;
        y[i] = 2.0f + (float)i / n;
    }
    
    // Warm cache
    for (int i = 0; i < WARMUP_RUNS; i++) {
        saxpy_(&n, 1.0f, x, &(int){1}, y, &(int){1});
    }
    
    // Measure
    for (int i = 0; i < runs; i++) {
        double start = get_time_ms();
        saxpy_(&n, 1.5f, x, &(int){1}, y, &(int){1});
        double end = get_time_ms();
        samples[i] = end - start;
    }
    
    BenchmarkStats stats = {0};
    calculate_stats(samples, runs, &stats);
    
    printf("SAXPY (n=%d): %.3f ms ± %.3f (min=%.3f, max=%.3f, p95=%.3f)\n",
           n, stats.mean, stats.stddev, stats.min, stats.max, stats.p95);
    printf("  Throughput: %.2f GFLOPS\n", 
           (2.0 * n / (stats.mean * 1e-3)) / 1e9);
    
    free(x);
    free(y);
    free(samples);
    
    return stats.mean;
}

int main(void) {
    printf("=== BLAS Level 1 Benchmark ===\n\n");
    
    int sizes[] = {100, 1000, 10000, 100000, 1000000};
    int num_sizes = sizeof(sizes) / sizeof(sizes[0]);
    
    for (int i = 0; i < num_sizes; i++) {
        benchmark_saxpy(sizes[i], BENCH_RUNS);
        printf("\n");
    }
    
    printf("Benchmark complete.\n");
    return 0;
}
```

### Step 3: Create Level 2 Benchmark Skeleton

**File**: `benchmarks/blas_l2_benchmark.c`

```c
#include <stdio.h>
#include <stdlib.h>
#include "blas_reference.h"
#include "benchmark_utils.h"

#define WARMUP_RUNS 5
#define BENCH_RUNS 20

double benchmark_dgemv(int n, int runs) {
    double* A = (double*)malloc(n * n * sizeof(double));
    double* x = (double*)malloc(n * sizeof(double));
    double* y = (double*)malloc(n * sizeof(double));
    double* samples = (double*)malloc(runs * sizeof(double));
    
    // Initialize
    for (int i = 0; i < n * n; i++) A[i] = 1.0 + (double)i / (n * n);
    for (int i = 0; i < n; i++) {
        x[i] = 1.0 + (double)i / n;
        y[i] = 0.0;
    }
    
    // Warm cache
    for (int i = 0; i < WARMUP_RUNS; i++) {
        dgemv_("N", &n, &n, 1.0, A, &n, x, &(int){1}, 0.0, y, &(int){1});
    }
    
    // Measure
    for (int i = 0; i < runs; i++) {
        double start = get_time_ms();
        dgemv_("N", &n, &n, 1.0, A, &n, x, &(int){1}, 0.0, y, &(int){1});
        double end = get_time_ms();
        samples[i] = end - start;
    }
    
    BenchmarkStats stats = {0};
    calculate_stats(samples, runs, &stats);
    
    printf("DGEMV (n=%d): %.3f ms ± %.3f (min=%.3f, max=%.3f)\n",
           n, stats.mean, stats.stddev, stats.min, stats.max);
    printf("  Throughput: %.2f GFLOPS\n",
           (2.0 * n * n / (stats.mean * 1e-3)) / 1e9);
    
    free(A);
    free(x);
    free(y);
    free(samples);
    
    return stats.mean;
}

int main(void) {
    printf("=== BLAS Level 2 Benchmark ===\n\n");
    
    int sizes[] = {256, 512, 1024, 2048, 4096};
    int num_sizes = sizeof(sizes) / sizeof(sizes[0]);
    
    for (int i = 0; i < num_sizes; i++) {
        benchmark_dgemv(sizes[i], BENCH_RUNS);
        printf("\n");
    }
    
    printf("Benchmark complete.\n");
    return 0;
}
```

### Step 4: Create Level 3 Benchmark Skeleton

**File**: `benchmarks/blas_l3_benchmark.c`

```c
#include <stdio.h>
#include <stdlib.h>
#include "blas_reference.h"
#include "benchmark_utils.h"

#define WARMUP_RUNS 3
#define BENCH_RUNS 10

double benchmark_dgemm(int n, int runs) {
    double* A = (double*)malloc(n * n * sizeof(double));
    double* B = (double*)malloc(n * n * sizeof(double));
    double* C = (double*)malloc(n * n * sizeof(double));
    double* samples = (double*)malloc(runs * sizeof(double));
    
    // Initialize
    for (int i = 0; i < n * n; i++) {
        A[i] = 1.0 + (double)i / (n * n);
        B[i] = 1.0 + (double)i / (n * n);
        C[i] = 0.0;
    }
    
    // Warm cache
    for (int i = 0; i < WARMUP_RUNS; i++) {
        dgemm_("N", "N", &n, &n, &n, 1.0, A, &n, B, &n, 0.0, C, &n);
    }
    
    // Measure
    for (int i = 0; i < runs; i++) {
        double start = get_time_ms();
        dgemm_("N", "N", &n, &n, &n, 1.0, A, &n, B, &n, 0.0, C, &n);
        double end = get_time_ms();
        samples[i] = end - start;
    }
    
    BenchmarkStats stats = {0};
    calculate_stats(samples, runs, &stats);
    
    printf("DGEMM (n=%d): %.3f ms ± %.3f (min=%.3f, max=%.3f)\n",
           n, stats.mean, stats.stddev, stats.min, stats.max);
    printf("  Throughput: %.2f GFLOPS\n",
           (2.0 * n * n * n / (stats.mean * 1e-3)) / 1e9);
    
    free(A);
    free(B);
    free(C);
    free(samples);
    
    return stats.mean;
}

int main(void) {
    printf("=== BLAS Level 3 Benchmark ===\n\n");
    
    int sizes[] = {256, 512, 1024, 2048};
    int num_sizes = sizeof(sizes) / sizeof(sizes[0]);
    
    for (int i = 0; i < num_sizes; i++) {
        benchmark_dgemm(sizes[i], BENCH_RUNS);
        printf("\n");
    }
    
    printf("Benchmark complete.\n");
    return 0;
}
```

---

## CMakeLists.txt Updates

Add to your main CMakeLists.txt:

```cmake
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

---

## Build & Run Commands

```powershell
# Build just the benchmarks
cmake --build build --config Release --target blas_l1_benchmark
cmake --build build --config Release --target blas_l2_benchmark
cmake --build build --config Release --target blas_l3_benchmark

# Run benchmarks
.\build\Release\blas_l1_benchmark.exe
.\build\Release\blas_l2_benchmark.exe
.\build\Release\blas_l3_benchmark.exe

# Save results
.\build\Release\blas_l1_benchmark.exe | Out-File -FilePath results_l1.txt
.\build\Release\blas_l2_benchmark.exe | Out-File -FilePath results_l2.txt
.\build\Release\blas_l3_benchmark.exe | Out-File -FilePath results_l3.txt
```

---

## Execution Timeline

1. **Create files** (15-30 min)
   - benchmark_utils.h
   - blas_l1_benchmark.c
   - blas_l2_benchmark.c
   - blas_l3_benchmark.c

2. **Update CMakeLists.txt** (5 min)
   - Add benchmark targets
   - Ensure proper includes/links

3. **Build** (5-10 min)
   - cmake --build for each target
   - Verify no compilation errors

4. **Run benchmarks** (10-30 min per level)
   - Baseline measurements
   - Multiple runs to reduce noise
   - Capture output

5. **Analyze results** (30-60 min)
   - Compare operations
   - Identify bottlenecks
   - Create report

---

## Expected Output Format

```
=== BLAS Level 1 Benchmark ===

SAXPY (n=100): 0.023 ms ± 0.004 (min=0.019, max=0.035, p95=0.029)
  Throughput: 0.87 GFLOPS

SAXPY (n=1000): 0.145 ms ± 0.012 (min=0.132, max=0.171, p95=0.162)
  Throughput: 0.83 GFLOPS

SAXPY (n=10000): 1.234 ms ± 0.089 (min=1.145, max=1.456, p95=1.389)
  Throughput: 0.81 GFLOPS

...

Benchmark complete.
```

---

## Troubleshooting

### Issue: Compilation error with saxpy_
**Solution**: Check that blas_reference.h exports the Fortran function names or create C wrappers

### Issue: Results too noisy
**Solution**: Increase BENCH_RUNS (50→100), disable Turbo Boost, close other applications

### Issue: Performance seems too low
**Solution**: Verify:
1. Compiler optimization flags (-O3)
2. CPU frequency (check with `wmic os get caption`)
3. Thermal throttling (check with `Get-Counter`)

---

## Next Steps After Week 1

Once benchmarks run successfully:
1. Generate results report (PHASE2_WEEK1_BENCHMARK_RESULTS.md)
2. Create performance graphs (n vs GFLOPS, n vs bandwidth)
3. Compare with/without C23 decorators
4. Start Phase 2 Week 2: Complex-precision conversion

---

**Ready to execute Phase 2 Week 1** ✅
