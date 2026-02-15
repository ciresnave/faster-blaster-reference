# Detailed Testing Specification for faster-blaster

**Purpose**: Complete specification for creating comprehensive test suite  
**Format**: Actionable test templates and checklist  
**Status**: Ready for implementation  
**Target**: 100% BLAS/LAPACK coverage with < 2 ULP error tolerance

---

## Test Categories

### 1. Unit Tests (Per Operation)

**Structure**:
```c
// tests/[level]/test_[operation].c
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include "../common/test_helpers.h"

// 1. Basic functionality test
void test_[operation]_basic() { ... }

// 2. Edge cases (zero, negative, special values)
void test_[operation]_edge_cases() { ... }

// 3. Numerical properties (commutativity, associativity, etc.)
void test_[operation]_numerical_properties() { ... }

// 4. Precision variants (S/D/C/Z comparisons)
void test_[operation]_precision_consistency() { ... }

// Main entry point
int main(void) {
    test_[operation]_basic();
    test_[operation]_edge_cases();
    test_[operation]_numerical_properties();
    test_[operation]_precision_consistency();
    printf("✅ All [operation] tests passed\n");
    return 0;
}
```

### 2. Cross-Backend Tests

**Compare Implementations**:
```c
// Compare output against reference backend
void test_[operation]_vs_reference() {
    // Generate test data
    // Compute with reference backend
    // Compute with optimized backend
    // Compare results within tolerance
    assert_near(result_optimized, result_reference, tolerance);
}
```

### 3. Performance Tests

**Measure Throughput**:
```c
void test_[operation]_performance() {
    // Warm up cache
    // Time 1000 iterations
    // Report GFLOP/s or memory bandwidth
    // Ensure no regression vs previous version
}
```

---

## BLAS Level 1 Test Specification

### Test Template: Vector Operation

**Operation**: `?AXPY` - y := α*x + y

**Test Cases**:

#### 1.1 Basic Functionality
```c
void test_saxpy_basic() {
    const int n = 100;
    float x[100], y[100], y_ref[100];
    float alpha = 2.5f;
    
    // Initialize
    for (int i = 0; i < n; ++i) {
        x[i] = (float)(i + 1);
        y[i] = (float)(n - i);
    }
    memcpy(y_ref, y, sizeof(y));
    
    // Reference: y_ref := 2.5*x + y_ref
    for (int i = 0; i < n; ++i) {
        y_ref[i] += alpha * x[i];
    }
    
    // Implementation: y := 2.5*x + y
    ptrdiff_t n_pd = n, one = 1;
    saxpy(&n_pd, &alpha, x, &one, y, &one);
    
    // Verify
    for (int i = 0; i < n; ++i) {
        assert_near(y[i], y_ref[i], 1e-5f, 
                   "SAXPY basic[%d]: %.9e vs %.9e", i, y[i], y_ref[i]);
    }
}
```

**Tolerance**: 1e-5 (FP32 relative error ≈ 1-2 ULP)

#### 1.2 Edge Cases
```c
void test_saxpy_edge_cases() {
    float x[] = {0.0f, 1.0f, -1.0f, 1e-38f, 1e38f, 1e-10f};
    float y[] = {0.0f, 1.0f, -1.0f, 1e-38f, 1e38f, 1e-10f};
    float y_ref[6];
    memcpy(y_ref, y, sizeof(y));
    
    float alpha = 1.0f;
    ptrdiff_t n = 6, one = 1;
    
    // Reference computation
    for (int i = 0; i < 6; ++i) {
        y_ref[i] += alpha * x[i];
    }
    
    // Test implementation
    saxpy(&n, &alpha, x, &one, y, &one);
    
    // Check each value
    for (int i = 0; i < 6; ++i) {
        if (isnan(y_ref[i])) {
            assert(isnan(y[i]), "SAXPY edge[%d]: expected NaN", i);
        } else if (isinf(y_ref[i])) {
            assert(isinf(y[i]) && signbit(y[i]) == signbit(y_ref[i]),
                   "SAXPY edge[%d]: expected %s inf", i, 
                   y_ref[i] > 0 ? "positive" : "negative");
        } else {
            float rel_err = fabsf(y[i] - y_ref[i]) / (fabsf(y_ref[i]) + 1e-10f);
            assert(rel_err < 1e-5f, 
                   "SAXPY edge[%d]: %.9e vs %.9e (rel_err %.2e)",
                   i, y[i], y_ref[i], rel_err);
        }
    }
}
```

**Tested Values**:
- Zero
- Unity (±1)
- Subnormal (1e-38)
- Very large (1e38)
- Very small difference (1e-10)
- Mixed signs

#### 1.3 Stride Variations
```c
void test_saxpy_strides() {
    float x[20], y[20];
    for (int i = 0; i < 20; ++i) {
        x[i] = i + 1;
        y[i] = 20 - i;
    }
    
    // Test stride=1 (unit)
    float y1[20];
    memcpy(y1, y, sizeof(y));
    ptrdiff_t n = 10, one = 1;
    float alpha = 1.5f;
    saxpy(&n, &alpha, x, &one, y1, &one);
    // Verify first 10 elements modified
    
    // Test stride=2 (every other)
    float y2[20];
    memcpy(y2, y, sizeof(y));
    ptrdiff_t two = 2;
    saxpy(&n, &alpha, x, &two, y2, &two);
    // Verify elements 0, 2, 4, ... 18 modified
    
    // Test negative stride
    float y3[20];
    memcpy(y3, y, sizeof(y));
    ptrdiff_t neg_one = -1;
    // After this, y3 should be processed backwards
    // (this tests implementation handles negative strides)
}
```

#### 1.4 Precision Consistency (S/D/C/Z)
```c
void test_axpy_all_precisions() {
    // Single precision
    float s_alpha = 2.5f;
    float s_x[] = {1.0f, 2.0f, 3.0f};
    float s_y[] = {1.0f, 1.0f, 1.0f};
    saxpy((ptrdiff_t[]){3}, &s_alpha, s_x, (ptrdiff_t[]){1}, s_y, (ptrdiff_t[]){1});
    // Expected: y = [3.5, 6.0, 8.5]
    assert_near(s_y[0], 3.5f, 1e-5f);
    
    // Double precision (higher precision)
    double d_alpha = 2.5;
    double d_x[] = {1.0, 2.0, 3.0};
    double d_y[] = {1.0, 1.0, 1.0};
    daxpy((ptrdiff_t[]){3}, &d_alpha, d_x, (ptrdiff_t[]){1}, d_y, (ptrdiff_t[]){1});
    // Expected: y = [3.5, 6.0, 8.5]
    assert_near(d_y[0], 3.5, 1e-14);
    
    // Complex single
    float _Complex c_alpha = 2.5f + 0.0fi;
    float _Complex c_x[] = {1.0f + 0.0fi, 2.0f + 0.0fi};
    float _Complex c_y[] = {1.0f + 0.0fi, 1.0f + 0.0fi};
    caxpy((ptrdiff_t[]){2}, &c_alpha, c_x, (ptrdiff_t[]){1}, c_y, (ptrdiff_t[]){1});
    assert_near(crealf(c_y[0]), 3.5f, 1e-5f);
    
    // Complex double
    double _Complex z_alpha = 2.5 + 0.0i;
    double _Complex z_x[] = {1.0 + 0.0i, 2.0 + 0.0i};
    double _Complex z_y[] = {1.0 + 0.0i, 1.0 + 0.0i};
    zaxpy((ptrdiff_t[]){2}, &z_alpha, z_x, (ptrdiff_t[]){1}, z_y, (ptrdiff_t[]){1});
    assert_near(creal(z_y[0]), 3.5, 1e-14);
}
```

---

## BLAS Level 2 Test Specification

### Test Template: Matrix-Vector Operation

**Operation**: `?GEMV` - y := α*A*x + β*y

#### 2.1 Basic GEMV Test
```c
void test_sgemv_basic() {
    // Create test matrix: A = [[1, 2], [3, 4], [5, 6]]  (3×2 matrix)
    // In column-major order: A = [1, 3, 5, 2, 4, 6]
    float A[] = {1, 3, 5, 2, 4, 6};
    float x[] = {1, 2};
    float y[] = {0, 0, 0};
    float y_expected[] = {0, 0, 0};
    
    // Expected: y = A*x = [1*1 + 2*2, 3*1 + 4*2, 5*1 + 6*2] = [5, 11, 17]
    for (int i = 0; i < 3; ++i) {
        y_expected[i] = A[i] * x[0] + A[i + 3] * x[1];
    }
    
    ptrdiff_t m = 3, n = 2, lda = 3, one = 1;
    float alpha = 1.0f, beta = 1.0f;
    char no_trans[] = "N";
    
    sgemv(no_trans, &m, &n, &alpha, A, &lda, 
          x, &one, &beta, y, &one);
    
    for (int i = 0; i < 3; ++i) {
        assert_near(y[i], y_expected[i], 1e-5f, 
                   "GEMV[%d]: %.6f vs %.6f", i, y[i], y_expected[i]);
    }
}
```

#### 2.2 Transpose Variants
```c
void test_sgemv_transpose() {
    // Test GEMV with transpose: y := α*A^T*x + β*y
    // A is 3×2, so A^T is 2×3
    // x should be length 3, y should be length 2
    
    float A[] = {1, 3, 5, 2, 4, 6};  // 3×2, column-major
    float x[] = {1, 2, 3};            // Length 3 (for A^T)
    float y[] = {0, 0};               // Length 2 (output)
    
    // Expected: y = A^T*x = [1*1+3*2+5*3, 2*1+4*2+6*3] = [22, 28]
    float y_expected[] = {22, 28};
    
    ptrdiff_t m = 3, n = 2, lda = 3, one = 1;
    float alpha = 1.0f, beta = 0.0f;
    char trans[] = "T";
    
    sgemv(trans, &m, &n, &alpha, A, &lda, 
          x, &one, &beta, y, &one);
    
    assert_near(y[0], y_expected[0], 1e-5f);
    assert_near(y[1], y_expected[1], 1e-5f);
}
```

#### 2.3 Ill-Conditioned Matrices
```c
void test_sgemv_hilbert_matrix() {
    // Hilbert matrix: H[i,j] = 1/(i+j+1)
    // Condition number grows exponentially with size
    
    const int n = 10;
    float H[100];  // 10×10
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            H[i + j * n] = 1.0f / (i + j + 2);  // +2 because 0-indexed
        }
    }
    
    // Create solution x_true = [1, 1, ..., 1]
    float x_true[10];
    for (int i = 0; i < n; ++i) x_true[i] = 1.0f;
    
    // Compute b = H*x_true
    float b[10] = {0};
    ptrdiff_t n_pd = n, lda = n, one = 1;
    float alpha = 1.0f, beta = 0.0f;
    char no_trans[] = "N";
    sgemv(no_trans, &n_pd, &n_pd, &alpha, H, &lda,
          x_true, &one, &beta, b, &one);
    
    // Now solve: y = H*b (y should be approximately x_true)
    float y[10] = {0};
    sgemv(no_trans, &n_pd, &n_pd, &alpha, H, &lda,
          b, &one, &beta, y, &one);
    
    // Check: ||y - x_true|| / ||x_true|| should be small
    float norm_error = 0.0f, norm_true = 0.0f;
    for (int i = 0; i < n; ++i) {
        norm_error += (y[i] - x_true[i]) * (y[i] - x_true[i]);
        norm_true += x_true[i] * x_true[i];
    }
    float rel_error = sqrtf(norm_error) / sqrtf(norm_true);
    assert(rel_error < 0.01f, "HILBERT: relative error %.2e", rel_error);
}
```

#### 2.4 Large Matrix Performance
```c
void test_sgemv_large_matrix() {
    const int m = 10000, n = 5000;
    float *A = malloc(m * n * sizeof(float));
    float *x = malloc(n * sizeof(float));
    float *y = malloc(m * sizeof(float));
    
    // Initialize randomly
    for (int i = 0; i < m * n; ++i) A[i] = random_float();
    for (int i = 0; i < n; ++i) x[i] = random_float();
    for (int i = 0; i < m; ++i) y[i] = 0.0f;
    
    // Time the operation
    struct timespec start, end;
    clock_gettime(CLOCK_MONOTONIC, &start);
    
    ptrdiff_t m_pd = m, n_pd = n, lda = m, one = 1;
    float alpha = 1.0f, beta = 0.0f;
    char no_trans[] = "N";
    sgemv(no_trans, &m_pd, &n_pd, &alpha, A, &lda,
          x, &one, &beta, y, &one);
    
    clock_gettime(CLOCK_MONOTONIC, &end);
    
    // Calculate GFLOPs: 2*m*n / time
    double elapsed = (end.tv_sec - start.tv_sec) + 
                     (end.tv_nsec - start.tv_nsec) / 1e9;
    double gflops = 2.0 * m * n / (elapsed * 1e9);
    
    printf("GEMV %.0f×%.0f: %.2f GFLOP/s\n", (float)m, (float)n, gflops);
    
    // Sanity check: y should not be all zeros
    float y_norm = 0.0f;
    for (int i = 0; i < m; ++i) y_norm += y[i] * y[i];
    assert(y_norm > 0, "GEMV result is zero!");
    
    free(A); free(x); free(y);
}
```

---

## BLAS Level 3 Test Specification

### Test Template: Matrix-Matrix Operation

**Operation**: `?GEMM` - C := α*A*B + β*C

#### 3.1 Basic GEMM Test
```c
void test_sgemm_basic_square() {
    // 3×3 matrices
    // A = [[1, 2], [3, 4], [5, 6]]
    // B = [[1, 2, 3], [4, 5, 6]]
    // Result should be C = A*B
    
    float A[] = {1, 3, 5, 2, 4, 6};        // 3×2 (col-major)
    float B[] = {1, 4, 2, 5, 3, 6};        // 2×3 (col-major)
    float C[] = {0, 0, 0, 0, 0, 0, 0, 0, 0}; // 3×3
    float C_expected[9];
    
    // Compute expected: C = A*B
    // C[0,0] = 1*1 + 2*4 = 9
    // C[1,0] = 3*1 + 4*4 = 19
    // C[2,0] = 5*1 + 6*4 = 29
    // etc.
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            C_expected[i + j * 3] = 0;
            for (int k = 0; k < 2; ++k) {
                C_expected[i + j * 3] += A[i + k * 3] * B[k + j * 2];
            }
        }
    }
    
    // Call GEMM
    ptrdiff_t m = 3, n = 3, k = 2;
    ptrdiff_t lda = 3, ldb = 2, ldc = 3;
    float alpha = 1.0f, beta = 0.0f;
    char no_trans[] = "N";
    
    sgemm(no_trans, no_trans, &m, &n, &k, 
          &alpha, A, &lda, B, &ldb, &beta, C, &ldc);
    
    // Verify
    for (int i = 0; i < 9; ++i) {
        assert_near(C[i], C_expected[i], 1e-5f,
                   "GEMM[%d]: %.6f vs %.6f", i, C[i], C_expected[i]);
    }
}
```

#### 3.2 Transpose Variants
```c
void test_sgemm_transpose() {
    // Test all 4 combinations:
    // C = A*B, A^T*B, A*B^T, A^T*B^T
    
    float A[] = {1, 2, 3, 4};     // 2×2
    float B[] = {5, 6, 7, 8};     // 2×2
    float C[4];
    
    // Test 1: C := A*B
    memset(C, 0, sizeof(C));
    ptrdiff_t two = 2;
    ptrdiff_t two_lda = 2, two_ldb = 2, two_ldc = 2;
    float alpha = 1.0f, beta = 0.0f;
    char no_trans[] = "N";
    char trans[] = "T";
    
    sgemm(no_trans, no_trans, &two, &two, &two,
          &alpha, A, &two_lda, B, &two_ldb, &beta, C, &two_ldc);
    
    // Expected: [[1*5+3*6, 1*7+3*8], [2*5+4*6, 2*7+4*8]]
    //         = [[23, 31], [34, 46]]
    assert_near(C[0], 23.0f, 1e-5f);
    assert_near(C[1], 34.0f, 1e-5f);
    
    // Test 2: C := A^T*B
    memset(C, 0, sizeof(C));
    sgemm(trans, no_trans, &two, &two, &two,
          &alpha, A, &two_lda, B, &two_ldb, &beta, C, &two_ldc);
    // A^T = [[1, 2], [3, 4]] (same for 2×2 symmetric)
    // Result should be same as test 1
    
    // Test 3: C := A*B^T
    memset(C, 0, sizeof(C));
    sgemm(no_trans, trans, &two, &two, &two,
          &alpha, A, &two_lda, B, &two_ldb, &beta, C, &two_ldc);
    // Expected: [[1*5+3*7, 1*6+3*8], [2*5+4*7, 2*6+4*8]]
    //         = [[26, 30], [38, 44]]
    assert_near(C[0], 26.0f, 1e-5f);
    
    // Test 4: C := A^T*B^T
    memset(C, 0, sizeof(C));
    sgemm(trans, trans, &two, &two, &two,
          &alpha, A, &two_lda, B, &two_ldb, &beta, C, &two_ldc);
}
```

#### 3.3 Scaling and Accumulation
```c
void test_sgemm_scaling() {
    float A[] = {1, 2, 3, 4};
    float B[] = {5, 6, 7, 8};
    float C[] = {10, 20, 30, 40};  // Initial C
    float C_expected[] = {10, 20, 30, 40};
    
    // Test: C := 2*A*B + 3*C
    ptrdiff_t two = 2;
    ptrdiff_t lda = 2, ldb = 2, ldc = 2;
    float alpha = 2.0f, beta = 3.0f;
    char no_trans[] = "N";
    
    // Compute expected
    // A*B computed above = [[23, 31], [34, 46]]
    // C_expected = 2*[[23, 31], [34, 46]] + 3*[[10, 20], [30, 40]]
    //            = [[46, 62], [68, 92]] + [[30, 60], [90, 120]]
    //            = [[76, 122], [158, 212]]
    C_expected[0] = 2*23 + 3*10;  // 76
    C_expected[1] = 2*34 + 3*20;  // 128
    C_expected[2] = 2*31 + 3*30;  // 152
    C_expected[3] = 2*46 + 3*40;  // 212
    
    sgemm(no_trans, no_trans, &two, &two, &two,
          &alpha, A, &lda, B, &ldb, &beta, C, &ldc);
    
    for (int i = 0; i < 4; ++i) {
        assert_near(C[i], C_expected[i], 1e-5f);
    }
}
```

#### 3.4 Unified Implementation Validation
```c
void test_sgemm_unified_vs_direct() {
    // Verify that fb_gemm_unified() produces identical results to sgemm()
    
    float A[100], B[100], C[100];
    float C_direct[100], C_unified[100];
    
    // Initialize test matrices (10×10 matrices)
    for (int i = 0; i < 100; ++i) {
        A[i] = random_float();
        B[i] = random_float();
        C[i] = random_float();
    }
    
    memcpy(C_direct, C, sizeof(C));
    memcpy(C_unified, C, sizeof(C));
    
    ptrdiff_t ten = 10;
    float alpha = 1.5f, beta = 0.5f;
    
    // Call direct GEMM
    char no_trans[] = "N";
    sgemm(no_trans, no_trans, &ten, &ten, &ten,
          &alpha, A, &ten, B, &ten, &beta, C_direct, &ten);
    
    // Call unified GEMM
    fb_status_t status = fb_gemm_unified(
        FB_PREC_FP32,          // Single precision
        FB_BATCH_SINGLE, 1,    // No batching
        FB_FUSION_NONE, FB_FUSION_NONE,  // No fusion
        FB_LAYOUT_COL_MAJOR, FB_TRANSPOSE_NO, FB_TRANSPOSE_NO,
        10, 10, 10,
        &alpha, A, 10, 0,      // stride_a=0 for single
        B, 10, 0,              // stride_b=0 for single
        &beta, C_unified, 10, 0, // stride_c=0 for single
        NULL                   // no fusion params
    );
    
    assert(status == FB_STATUS_SUCCESS);
    
    // Compare results
    float max_diff = 0.0f;
    for (int i = 0; i < 100; ++i) {
        float diff = fabsf(C_direct[i] - C_unified[i]);
        if (diff > max_diff) max_diff = diff;
        
        assert_near(C_direct[i], C_unified[i], 1e-5f,
                   "Unified vs Direct[%d]: %.9e vs %.9e", 
                   i, C_direct[i], C_unified[i]);
    }
    
    printf("✅ GEMM Unified == Direct (max diff: %.2e)\n", max_diff);
}
```

---

## Test Helper Functions

### Location: `tests/common/test_helpers.h`

```c
#ifndef TEST_HELPERS_H
#define TEST_HELPERS_H

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Floating-point comparison with tolerance
void assert_near(float actual, float expected, float tol, 
                 const char *fmt, ...) {
    float rel_err = fabsf(actual - expected) / (fabsf(expected) + 1e-10f);
    if (rel_err > tol) {
        char buf[512];
        va_list args;
        va_start(args, fmt);
        vsnprintf(buf, sizeof(buf), fmt, args);
        va_end(args);
        
        fprintf(stderr, "❌ FAILED: %s\n", buf);
        fprintf(stderr, "   Expected: %.15e\n", expected);
        fprintf(stderr, "   Actual:   %.15e\n", actual);
        fprintf(stderr, "   RelErr:   %.2e (tolerance: %.2e)\n", rel_err, tol);
        exit(1);
    }
}

// Double-precision version
void assert_near_d(double actual, double expected, double tol,
                   const char *fmt, ...) {
    double rel_err = fabs(actual - expected) / (fabs(expected) + 1e-20);
    if (rel_err > tol) {
        char buf[512];
        va_list args;
        va_start(args, fmt);
        vsnprintf(buf, sizeof(buf), fmt, args);
        va_end(args);
        
        fprintf(stderr, "❌ FAILED: %s\n", buf);
        fprintf(stderr, "   Expected: %.20e\n", expected);
        fprintf(stderr, "   Actual:   %.20e\n", actual);
        fprintf(stderr, "   RelErr:   %.2e (tolerance: %.2e)\n", rel_err, tol);
        exit(1);
    }
}

// Vector comparison
void assert_vectors_near(const float *actual, const float *expected,
                         int n, float tol, const char *msg) {
    int first_error = -1;
    float max_rel_err = 0.0f;
    
    for (int i = 0; i < n; ++i) {
        float rel_err = fabsf(actual[i] - expected[i]) / 
                        (fabsf(expected[i]) + 1e-10f);
        if (rel_err > max_rel_err) max_rel_err = rel_err;
        
        if (rel_err > tol && first_error < 0) {
            first_error = i;
        }
    }
    
    if (first_error >= 0) {
        fprintf(stderr, "❌ FAILED: %s\n", msg);
        fprintf(stderr, "   First error at index %d\n", first_error);
        fprintf(stderr, "   Expected[%d]: %.15e\n", first_error, expected[first_error]);
        fprintf(stderr, "   Actual[%d]:   %.15e\n", first_error, actual[first_error]);
        fprintf(stderr, "   Max RelErr: %.2e (tolerance: %.2e)\n", max_rel_err, tol);
        exit(1);
    }
}

// Random matrix generation
void generate_random_matrix(float *A, int m, int n) {
    for (int i = 0; i < m * n; ++i) {
        A[i] = (float)rand() / RAND_MAX * 2.0f - 1.0f;  // [-1, 1]
    }
}

void generate_random_vector(float *x, int n) {
    for (int i = 0; i < n; ++i) {
        x[i] = (float)rand() / RAND_MAX * 2.0f - 1.0f;
    }
}

// Hilbert matrix (ill-conditioned)
void generate_hilbert_matrix(float *H, int n) {
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            H[i + j * n] = 1.0f / (i + j + 2);  // 0-indexed, so i+j+2
        }
    }
}

// Pascal matrix (structured)
void generate_pascal_matrix(float *P, int n) {
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            // Binomial coefficient C(i+j, i)
            int coeff = 1;
            for (int k = 0; k < i; ++k) {
                coeff = coeff * (i + j - k) / (k + 1);
            }
            P[i + j * n] = (float)coeff;
        }
    }
}

#endif // TEST_HELPERS_H
```

---

## Test Execution Workflow

### Step 1: Build Tests
```bash
cd faster-blaster-reference
mkdir -p build && cd build
cmake .. -DBUILD_TESTS=ON
cmake --build . --config Release
```

### Step 2: Run Individual Test Suite
```bash
# BLAS Level 1
ctest -R "blas_level1" -V

# BLAS Level 2
ctest -R "blas_level2" -V

# Specific operation
ctest -R "saxpy" -V
```

### Step 3: Cross-Backend Comparison
```bash
# Run test and compare with MKL
python3 ../tools/compare_backends.py saxpy --backends=mkl,openblas,reference

# Generate detailed report
python3 ../tools/generate_test_report.py
```

### Step 4: Performance Profiling
```bash
# Run performance tests (optional, slow)
ctest -R "performance" -V --timeout 300

# Generate performance report
python3 ../tools/profile_report.py
```

---

## Test Coverage Goals

**Phase 1 (BLAS)**:
- ✅ 100% operation coverage (174 ops)
- ✅ 95%+ code path coverage
- ✅ All precision variants (S/D/C/Z)
- ✅ All edge cases (NaN, Inf, subnormal, etc.)
- ✅ All stride variations (unit, multi, negative)
- ✅ Performance baseline established

**Phase 2 (LAPACK)**:
- ✅ Tier 1 drivers (24 ops) fully tested
- ✅ All factorizations tested
- ✅ Numerical stability verified
- ✅ Ill-conditioned matrices handled

**Success Criteria**:
- ✅ < 2 ULP error on all operations
- ✅ 0 test failures
- ✅ Cross-backend consistency verified
- ✅ Performance within 80% of reference (if applicable)

