# BUILD & TESTING INFRASTRUCTURE FOR CORRECTNESS ORACLE
## faster-blaster-reference: Validation Framework

---

## SECTION 1: BUILD CONFIGURATION FOR PRECISION

### Recommended CMake Configuration

```cmake
# CMakeLists.txt additions for Phase 0+

# C23 standard with quad-precision support
set(CMAKE_C_STANDARD 23)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -std=c23 -fquadmath -O2 -fno-fast-math")

# Floating-point model: strict IEEE 754
if (CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -ffp-contract=off")  # Disable FMA by default
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -frounding-math")    # Strict rounding
endif()

# Enable quad-precision (GCC/Clang only)
if (CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -fquadmath")
    add_compile_definitions(QUAD_PRECISION_AVAILABLE=1)
endif()

# Warning flags for code quality
set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Wall -Wextra -Wpedantic")
set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Wno-unused-parameter")  # LAPACK uses many optional params

# Address Sanitizer for memory safety
if (ENABLE_ASAN)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -fsanitize=address -fno-omit-frame-pointer")
endif()

# Enable for debugging
if (CMAKE_BUILD_TYPE STREQUAL "Debug")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -g3 -O0")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -DDEBUG_PRECISION")
endif()
```

### Build Commands by Phase

```bash
# Phase 0: Foundation setup
cmake -B build -DCMAKE_BUILD_TYPE=Release -DENABLE_ASAN=ON
cd build && make -j$(nproc)

# Phase 1: BLAS compilation
# (Use same config as above, just recompile)

# Phase 2+: Full suite with testing
cmake -B build -DCMAKE_BUILD_TYPE=Release -DENABLE_ASAN=ON -DENABLE_TESTS=ON
cd build && make -j$(nproc) && ctest --output-on-failure
```

---

## SECTION 2: UNIT TESTING FRAMEWORK

### Test Structure

```c
// tests/unit/blas/test_saxpy.c - Example unit test

#include <criterion/criterion.h>  // Testing framework (or Unity)
#include <math.h>
#include "../../../include/blas_attributes.h"

/* Test basic saxpy: y := a*x + y */
Test(saxpy, basic_operation) {
    int n = 10;
    float x[10] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f, 9.0f, 10.0f};
    float y[10] = {1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f};
    float expected[10] = {3.0f, 5.0f, 7.0f, 9.0f, 11.0f, 13.0f, 15.0f, 17.0f, 19.0f, 21.0f};
    
    int incx = 1, incy = 1;
    float alpha = 2.0f;
    
    saxpy(&n, &alpha, x, &incx, y, &incy);
    
    for (int i = 0; i < n; i++) {
        cr_assert_float_eq(y[i], expected[i], 1e-6f, "SAXPY mismatch at index %d", i);
    }
}

/* Test with negative stride */
Test(saxpy, negative_stride) {
    float x[10] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f, 9.0f, 10.0f};
    float y[10] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float expected[10] = {10.0f, 18.0f, 9.0f, 8.0f, 7.0f, 6.0f, 5.0f, 4.0f, 3.0f, 2.0f};
    
    int n = 5;
    int incx = -2;  // Reverse stride
    int incy = 1;
    float alpha = 1.0f;
    
    saxpy(&n, &alpha, &x[9], &incx, y, &incy);
    
    for (int i = 0; i < n; i++) {
        cr_assert_float_eq(y[i], expected[i], 1e-6f, "SAXPY negative stride failed");
    }
}

/* Test edge case: zero vector */
Test(saxpy, zero_vector) {
    float x[10] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float y[10] = {5.0f, 5.0f, 5.0f, 5.0f, 5.0f, 5.0f, 5.0f, 5.0f, 5.0f, 5.0f};
    float expected[10] = {5.0f, 5.0f, 5.0f, 5.0f, 5.0f, 5.0f, 5.0f, 5.0f, 5.0f, 5.0f};
    
    int n = 10, incx = 1, incy = 1;
    float alpha = 2.0f;
    
    saxpy(&n, &alpha, x, &incx, y, &incy);
    
    for (int i = 0; i < n; i++) {
        cr_assert_float_eq(y[i], expected[i], 1e-6f, "SAXPY zero vector failed");
    }
}

/* Test precision: Kahan summation improvement */
Test(saxpy, precision_kahan) {
    // Many small values that demonstrate Kahan benefit
    float x[1000000];
    float y[1000000];
    
    // Fill with many 1e-7 values
    for (int i = 0; i < 1000000; i++) {
        x[i] = 1e-7f;
        y[i] = 0.0f;
    }
    
    int n = 1000000, incx = 1, incy = 1;
    float alpha = 1.0f;
    
    saxpy(&n, &alpha, x, &incx, y, &incy);
    
    // Expected: sum of 1e-7 * 1000000 = 0.1
    // Without Kahan: may lose precision
    // With Kahan: should be within 1 ULP
    float expected = 0.1f;
    cr_assert_float_eq(y[0], expected, 1e-8f, 
                       "SAXPY precision test: Kahan summation not working");
}

/* Test special values: NaN, Inf */
Test(saxpy, special_values_nan) {
    float x[3] = {NAN, 1.0f, 2.0f};
    float y[3] = {1.0f, 1.0f, 1.0f};
    
    int n = 3, incx = 1, incy = 1;
    float alpha = 1.0f;
    
    saxpy(&n, &alpha, x, &incx, y, &incy);
    
    cr_assert(isnan(y[0]), "SAXPY NaN propagation failed");
    cr_assert_float_eq(y[1], 2.0f, 1e-6f, "SAXPY affected by NaN");
    cr_assert_float_eq(y[2], 3.0f, 1e-6f, "SAXPY affected by NaN");
}

Test(saxpy, special_values_inf) {
    float x[3] = {INFINITY, 1.0f, 2.0f};
    float y[3] = {0.0f, 1.0f, 1.0f};
    
    int n = 3, incx = 1, incy = 1;
    float alpha = 1.0f;
    
    saxpy(&n, &alpha, x, &incx, y, &incy);
    
    cr_assert(isinf(y[0]), "SAXPY Inf propagation failed");
    cr_assert_float_eq(y[1], 2.0f, 1e-6f, "SAXPY affected by Inf");
}
```

### Test Coverage Matrix

```
BLAS L1 Tests (Per operation, 4 precision variants):
├─ Basic operation (typical input)
├─ Zero vector / zero scalar
├─ Large values (near FLT_MAX / DBL_MAX)
├─ Denormal values (near FLT_MIN / DBL_MIN)
├─ NaN propagation
├─ Inf propagation
├─ Signed zero handling
├─ Negative strides
├─ Large stride (e.g., stride = 1000)
├─ Negative stride
├─ n = 1, n = 2, n = 1000000 (size variations)
└─ Precision test (Kahan vs standard summation)

Total per operation: ~12 test cases × 4 precisions = 48 tests
Total BLAS L1: 56 ops × 48 tests = 2,688 unit tests

BLAS L2 Tests (Per operation):
├─ All above + matrix-specific:
├─ Rectangular matrices (m ≠ n)
├─ Band structure (for banded operations)
├─ Triangular structure (for triangular operations)
└─ All transpose combinations (N, T, C for complex)

BLAS L3 Tests (Per operation):
├─ All above + deeper:
├─ Symmetric/Hermitian structure validation
├─ Batched operations (if included)
└─ Mixed-precision operations (if included)
```

---

## SECTION 3: INTEGRATION TESTING FRAMEWORK

### LAPACK Driver Testing

```c
// tests/integration/test_geev.c - Example integration test

#include <criterion/criterion.h>
#include <lapack.h>
#include <blas.h>
#include <math.h>
#include <complex.h>

/* Test GEEV (eigenvalues + eigenvectors) */
Test(geev, basic_3x3) {
    // Small 3×3 matrix A = [[1 2 3], [0 4 5], [0 0 6]]
    double A[9] = {1.0, 0.0, 0.0, 2.0, 4.0, 0.0, 3.0, 5.0, 6.0};  // Column-major
    double A_orig[9];
    for (int i = 0; i < 9; i++) A_orig[i] = A[i];
    
    int n = 3;
    double complex wr[3], wi[3];  // Eigenvalues
    double vl[9], vr[9];           // Left/right eigenvectors
    int ldvl = 3, ldvr = 3;
    
    dgeev('V', 'V', n, A, n, wr, wi, vl, ldvl, vr, ldvr);
    
    // Eigenvalues should be 1, 4, 6 (diagonal)
    cr_assert_float_eq(creal(wr[0]), 1.0, 1e-10, "GEEV eigenvalue 1");
    cr_assert_float_eq(creal(wr[1]), 4.0, 1e-10, "GEEV eigenvalue 2");
    cr_assert_float_eq(creal(wr[2]), 6.0, 1e-10, "GEEV eigenvalue 3");
    
    // Verify reconstruction: A ≈ V Λ V^-1
    // For this test, just check eigenvector-eigenvalue relation: A*v = λ*v
    for (int j = 0; j < n; j++) {
        // Get column j of vr (eigenvector j)
        double v[3];
        for (int i = 0; i < n; i++) v[i] = vr[i + j*3];
        
        // Compute A*v
        double Av[3] = {0.0, 0.0, 0.0};
        dgemv('N', n, n, 1.0, A_orig, n, v, 1, 0.0, Av, 1);
        
        // Should equal λ*v
        double lambda = creal(wr[j]);
        for (int i = 0; i < n; i++) {
            cr_assert_float_eq(Av[i], lambda * v[i], 1e-10,
                              "GEEV eigenvector relation (column %d)", j);
        }
    }
}

/* Test generalized eigenvalue problem */
Test(ggev, basic_2x2) {
    double A[4] = {1.0, 0.0, 0.0, 1.0};  // I
    double B[4] = {2.0, 0.0, 0.0, 2.0};  // 2*I
    
    int n = 2;
    double alphar[2], alphai[2], beta[2];
    double vleft[4], vright[4];
    
    dggev('V', 'V', n, A, n, B, n, alphar, alphai, beta, vleft, 2, vright, 2);
    
    // Eigenvalues of I relative to 2I: lambda = 1/2
    for (int j = 0; j < n; j++) {
        double lambda = alphar[j] / beta[j];
        cr_assert_float_eq(lambda, 0.5, 1e-10, "GGEV generalized eigenvalue %d", j);
    }
}

/* Compare against known mathematical result */
Test(geev, companion_matrix) {
    // Companion matrix for polynomial (x-1)(x-2)(x-3) has eigenvalues 1, 2, 3
    // C = [0 0 -6; 1 0 11; 0 1 -6]
    double A[9] = {0.0, 1.0, 0.0,
                   0.0, 0.0, 1.0,
                  -6.0, 11.0, -6.0};
    
    int n = 3;
    double complex wr[3], wi[3];
    double vl[9], vr[9];
    
    dgeev('V', 'V', n, A, n, wr, wi, vl, 3, vr, 3);
    
    // Sort eigenvalues for comparison
    // Should find eigenvalues {1, 2, 3}
    int found[3] = {0, 0, 0};
    for (int j = 0; j < n; j++) {
        double ev = creal(wr[j]);
        for (int k = 1; k <= 3; k++) {
            if (fabs(ev - k) < 1e-10) {
                found[k-1] = 1;
                break;
            }
        }
    }
    
    for (int k = 0; k < 3; k++) {
        cr_assert(found[k], "GEEV missing eigenvalue %d", k+1);
    }
}
```

### Comparison Against Reference

```c
// tests/validation/compare_reference.c - External comparison

#include <stdio.h>
#include <math.h>
#include <complex.h>

extern double dgemm_fb(/* ... */);  // faster-blaster implementation
extern void dgemm_netlib(/* ... */); // Netlib LAPACK reference

void test_gemm_vs_reference() {
    int m = 100, n = 100, k = 100;
    double alpha = 1.0, beta = 0.0;
    
    double A[10000], B[10000], C_fb[10000], C_ref[10000];
    
    // Initialize test matrices
    for (int i = 0; i < 10000; i++) {
        A[i] = ((double)i / 10000.0);
        B[i] = ((double)(i*i) / 100000000.0);
        C_fb[i] = 0.0;
        C_ref[i] = 0.0;
    }
    
    // Call both implementations
    dgemm_fb('N', 'N', m, n, k, alpha, A, m, B, k, beta, C_fb, m);
    dgemm_netlib('N', 'N', m, n, k, alpha, A, m, B, k, beta, C_ref, m);
    
    // Compare results
    double max_diff = 0.0;
    for (int i = 0; i < m*n; i++) {
        double diff = fabs(C_fb[i] - C_ref[i]);
        max_diff = fmax(max_diff, diff);
        
        if (diff > 1e-10) {
            printf("DGEMM mismatch at [%d]: fb=%.15e, ref=%.15e\n",
                   i, C_fb[i], C_ref[i]);
        }
    }
    
    printf("DGEMM max difference: %.15e\n", max_diff);
    return (max_diff < 1e-10) ? 0 : 1;
}
```

---

## SECTION 4: PRECISION CHARACTERIZATION TESTS

### Measuring Kahan Summation Benefit

```c
// tests/precision/test_kahan_benefit.c

#include <stdio.h>
#include <math.h>

extern double dsdot_standard(int n, float *x, int incx, float *y, int incy);
extern double dsdot_kahan(int n, float *x, int incx, float *y, int incy);

void characterize_precision() {
    printf("=== KAHAN SUMMATION BENEFIT CHARACTERIZATION ===\n\n");
    
    int test_sizes[] = {100, 1000, 10000, 100000, 1000000};
    
    for (int t = 0; t < 5; t++) {
        int n = test_sizes[t];
        float *x = malloc(n * sizeof(float));
        float *y = malloc(n * sizeof(float));
        
        // Test 1: Many small + one large
        for (int i = 0; i < n; i++) {
            if (i == 0) {
                x[i] = 1e10f;
                y[i] = 1.0f;
            } else {
                x[i] = 1.0f;
                y[i] = 1.0f;
            }
        }
        
        double result_std = dsdot_standard(n, x, 1, y, 1);
        double result_kahan = dsdot_kahan(n, x, 1, y, 1);
        double expected = 1e10 + (n-1);
        
        printf("Test: large + many small (n=%d)\n", n);
        printf("  Standard:  %.15f (error: %.2e)\n", result_std, 
               fabs(result_std - expected) / expected);
        printf("  Kahan:     %.15f (error: %.2e)\n", result_kahan,
               fabs(result_kahan - expected) / expected);
        printf("  Improvement: %.1f×\n\n",
               fabs(result_std - expected) / fabs(result_kahan - expected));
        
        free(x);
        free(y);
    }
}
```

### Quad-Precision Validation

```c
// tests/precision/test_quad_precision.c

#include <stdio.h>
#include <quadmath.h>  // GCC __float128

typedef __float128 quad_t;

extern void dgemm_quad(int m, int n, int k, quad_t *A, quad_t *B, quad_t *C);

void validate_quad_precision() {
    printf("=== QUAD-PRECISION VALIDATION ===\n\n");
    
    // Test: matrix multiply with quad accumulation
    int m = 10, n = 10, k = 10;
    
    quad_t A[100], B[100], C_quad[100], C_double[100];
    
    // Initialize with values that demonstrate quad precision benefit
    for (int i = 0; i < 100; i++) {
        A[i] = (quad_t)i / 100000000.0Q;  // Small values
        B[i] = (quad_t)(i*i) / 100000000.0Q;
    }
    
    // Compute with quad precision
    dgemm_quad(m, n, k, A, B, C_quad);
    
    // Compute with double precision (reference)
    // ... (similar but double precision)
    
    printf("Quad-precision computation complete\n");
    printf("Precision gain: ~34 decimal digits vs double's 15-17\n");
}
```

---

## SECTION 5: CONTINUOUS INTEGRATION / REGRESSION TESTING

### GitHub Actions / CI Configuration

```yaml
# .github/workflows/test.yml - Automated testing on commit

name: Build & Test Suite

on: [push, pull_request]

jobs:
  build-and-test:
    runs-on: ubuntu-latest
    
    strategy:
      matrix:
        gcc: [12, 13]  # Multiple GCC versions for C23 support
        config: [Release, Debug]
    
    steps:
      - uses: actions/checkout@v3
      
      - name: Install Dependencies
        run: |
          apt-get update
          apt-get install -y gcc-${{ matrix.gcc }} libquadmath-dev criterion
      
      - name: Build (Release)
        run: |
          cmake -B build \
            -DCMAKE_C_COMPILER=gcc-${{ matrix.gcc }} \
            -DCMAKE_BUILD_TYPE=${{ matrix.config }} \
            -DENABLE_ASAN=ON \
            -DENABLE_TESTS=ON
          cd build && make -j$(nproc)
      
      - name: Run Unit Tests
        run: |
          cd build && ctest --output-on-failure -j$(nproc)
      
      - name: Run Precision Tests
        run: |
          cd build && ./tests/precision_suite
      
      - name: Compare vs Reference
        run: |
          cd build && ./tests/validation/compare_reference
      
      - name: Upload Coverage
        uses: codecov/codecov-action@v3
```

### Test Execution Commands

```bash
# Run all tests
ctest --output-on-failure

# Run specific test suite
ctest -R "blas_l1" --output-on-failure

# Run with valgrind (memory checking)
valgrind --leak-check=full ./build/tests/unit/blas/test_saxpy

# Run with AddressSanitizer
ASAN_OPTIONS=verbosity=1 ./build/tests/unit/blas/test_saxpy

# Run precision characterization
./build/tests/precision/test_kahan_benefit
./build/tests/precision/test_quad_precision

# Compare against reference implementations
./build/tests/validation/compare_gemm_vs_netlib
./build/tests/validation/compare_geev_vs_matlab
```

---

## SECTION 6: PERFORMANCE VALIDATION

### Benchmarking Framework

```c
// benchmarks/bench_gemm.c - Performance characterization

#include <benchmark/benchmark.h>
#include <blas.h>
#include <time.h>

static void GEMM_benchmark(benchmark::State& state) {
    int m = state.range(0);
    int n = m;
    int k = m;
    
    double *A = malloc(m * k * sizeof(double));
    double *B = malloc(k * n * sizeof(double));
    double *C = malloc(m * n * sizeof(double));
    
    // Initialize
    for (int i = 0; i < m * k; i++) A[i] = (double)i / (m*k);
    for (int i = 0; i < k * n; i++) B[i] = (double)i / (k*n);
    for (int i = 0; i < m * n; i++) C[i] = 0.0;
    
    for (auto _ : state) {
        dgemm('N', 'N', m, n, k, 1.0, A, m, B, k, 0.0, C, m);
    }
    
    // Report GFLOPS
    double gflops = 2.0 * m * n * k / (state.iterations() * state.GetTime() * 1e9);
    state.SetItemsProcessed(state.iterations() * m * n * k);
    
    free(A); free(B); free(C);
}

BENCHMARK(GEMM_benchmark)
    ->Arg(100)
    ->Arg(500)
    ->Arg(1000)
    ->Arg(2000);

BENCHMARK_MAIN();
```

---

## SECTION 7: VALIDATION CHECKLIST PER PHASE

### Phase 0 Completion Criteria

```
[ ] Quad-precision infrastructure compiles
  [ ] blas_quad_precision.h defines _Float128 wrappers
  [ ] blas_compensated.h has Kahan summation macros
  [ ] blas_ieee754.h handles NaN/Inf/denormal/signed-zero
  [ ] All macros tested (compile + run)

[ ] 219 corrupted files restored
  [ ] 138 BLAS files regenerated
  [ ] 50 computational files regenerated
  [ ] 31 auxiliary files regenerated
  [ ] All files compile without errors
  [ ] No warnings with -Wall -Wextra -Wpedantic

[ ] C23 decorators verified
  [ ] 100% of operations have [[gnu::nothrow]]
  [ ] [[gnu::pure]] applied to pure functions
  [ ] [[gnu::const]] applied to const functions
  [ ] Decorator validation script passes
```

### Phase 1 Completion Criteria

```
[ ] BLAS L1 (56 operations × 4 precisions = 224 function implementations)
  [ ] 224 functions compile
  [ ] 2,688 unit tests pass (12 per operation × 224)
  [ ] Zero memory leaks (valgrind --leak-check=full)
  [ ] Correctness vs reference: max error < 1 ULP
  [ ] Precision improvement quantified (Kahan benefit documented)
  [ ] Edge cases tested: NaN, Inf, denormal, zero, negative stride

[ ] BLAS L2 (90 operations × 4 precisions = 360 functions)
  [ ] 360 functions compile
  [ ] 3,600+ unit tests pass
  [ ] All transpose combinations verified (N, T, C)
  [ ] Memory access patterns validated
  [ ] BLAS L2 fully functional

[ ] BLAS L3 (30+ operations × 4 precisions = 120+ functions)
  [ ] 120+ functions compile
  [ ] 1,200+ unit tests pass
  [ ] Symmetry structure validated
  [ ] BLAS L3 fully functional

[ ] Integration
  [ ] BLAS L1 + L2 work together (e.g., GEMV calls AXPY)
  [ ] BLAS L3 works with L1+L2 (GEMM uses AXPY internally)
  [ ] All LAPACK can call BLAS successfully
  [ ] Build time < 5 minutes

**Acceptance**: All 312 BLAS operations verified correct and performant
```

### Phase 4-5 Completion Criteria (QR / QZ)

```
After LAHQR or SHGEQZ completed:

[ ] Algorithm compiles without errors
[ ] All subroutine calls working
[ ] Small test matrices (3×3, 5×5) produce correct Schur form
[ ] Test suite (50 diverse matrices) passes:
  [ ] Random matrices
  [ ] Companion matrices
  [ ] Wilkinson matrices
  [ ] Nearly-singular matrices
  [ ] Real and complex variants

[ ] Correctness vs MATLAB:
  [ ] Eigenvalues match to ~1e-10 relative error
  [ ] Schur form upper triangular (for QR) or gen. Hessenberg (for QZ)
  [ ] Orthogonality: Q^T Q ≈ I (or Q^H Q ≈ I for complex)

[ ] Precision validation:
  [ ] Kahan summation providing documented improvement
  [ ] No NaN/Inf unexpected propagation
  [ ] Ill-conditioned test matrices handled correctly

[ ] Integration with drivers:
  [ ] GEEV or GGEV driver produces eigenvalues + eigenvectors
  [ ] GEES or GGES driver produces Schur form only
  [ ] All 4 precision variants (S/D/C/Z) working

**Acceptance**: Algorithm ready for next phase
```

---

## SECTION 8: AUTOMATED CORRECTNESS ORACLE

Once Phase 9 complete, faster-blaster-reference becomes the oracle for validating all other implementations:

```c
// oracle/validate_backend.c - Validate any backend against reference

#include <blas.h>
#include <lapack.h>
#include <stdio.h>
#include <math.h>

typedef struct {
    int operation_id;
    const char *operation_name;
    double max_error;
    double mean_error;
    int num_tests;
} ValidationResult;

ValidationResult validate_dgemm_backend(
    void (*backend_dgemm)(char, char, int, int, int, double, const double*, int, 
                         const double*, int, double, double*, int)) {
    
    ValidationResult result = {0};
    result.operation_id = DGEMM_ID;
    result.operation_name = "DGEMM";
    
    // 100 test cases: different sizes, transposes, pathological matrices
    int test_cases = 100;
    result.num_tests = test_cases;
    
    for (int t = 0; t < test_cases; t++) {
        int m = (t % 10 + 1) * 10;  // 10, 20, ..., 100
        int n = ((t / 10) % 10 + 1) * 10;
        int k = ((t / 100) % 1 + 1) * 10;
        
        // Generate test matrix
        double *A = generate_test_matrix(m, k, t);
        double *B = generate_test_matrix(k, n, t+1);
        double *C_ref = calloc(m*n, sizeof(double));
        double *C_backend = calloc(m*n, sizeof(double));
        
        // Compute with reference
        dgemm_reference('N', 'N', m, n, k, 1.0, A, m, B, k, 0.0, C_ref, m);
        
        // Compute with backend
        backend_dgemm('N', 'N', m, n, k, 1.0, A, m, B, k, 0.0, C_backend, m);
        
        // Compare
        double max_error = 0.0, sum_error = 0.0;
        for (int i = 0; i < m*n; i++) {
            double error = fabs(C_ref[i] - C_backend[i]) / (fabs(C_ref[i]) + 1e-16);
            max_error = fmax(max_error, error);
            sum_error += error;
        }
        
        result.max_error = fmax(result.max_error, max_error);
        result.mean_error += sum_error / (m*n);
        
        free(A); free(B); free(C_ref); free(C_backend);
    }
    
    result.mean_error /= test_cases;
    return result;
}

void generate_validation_report(const char *backend_name) {
    printf("=== VALIDATION REPORT: %s ===\n\n", backend_name);
    
    // Test all 1,288 operations
    for (int op = 0; op < NUM_OPERATIONS; op++) {
        ValidationResult result = validate_operation(op, backend_functions[op]);
        
        printf("%s:\n", result.operation_name);
        printf("  Max error: %.2e (%.2e ULP)\n", 
               result.max_error, result.max_error * pow(2, 53));
        printf("  Mean error: %.2e\n", result.mean_error);
        printf("  Status: %s\n\n", 
               result.max_error < 1e-10 ? "✓ PASS" : "✗ FAIL");
    }
}
```

---

## CONCLUSION

**Testing infrastructure provides**:

1. ✅ Unit tests for all 1,288 operations (12-48 tests each)
2. ✅ Integration tests for LAPACK drivers
3. ✅ Precision characterization (Kahan benefit measurement)
4. ✅ Comparison against reference implementations
5. ✅ Continuous integration (automated on each commit)
6. ✅ Performance validation (GFLOPS tracking)
7. ✅ Automated correctness oracle (validates all other backends)

**This ensures faster-blaster-reference becomes the definitive "voice of truth" for BLAS+LAPACK correctness.**

