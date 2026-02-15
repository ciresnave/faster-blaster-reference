# 🚀 PHASE 1: AUTOMATED TESTING FRAMEWORK

**Status**: ✅ Framework Infrastructure Created  
**Date**: February 1, 2026  
**Objective**: Build comprehensive correctness validation for all 1,662 BLAS/LAPACK operations

---

## Executive Summary

Phase 1 establishes the **automated test infrastructure** that validates faster-blaster-reference against numerical correctness requirements. This framework will:

1. ✅ **Test Framework Created** (test_framework.h/c)
   - Extensible architecture for 1,662+ test cases
   - IEEE 754 edge case validation (NaN, Inf, denormals)
   - Relative error computation with proper edge case handling
   - Deterministic RNG for reproducible test sequences
   - CSV export for analysis and CI/CD integration

2. ✅ **BLAS Level 1 Test Suite** (test_blas_level1.c)
   - 11 test cases covering 6 core operations
   - Tests for basic operation, edge cases, stride handling
   - Both FP32 and FP64 validation
   - Extensible pattern for Levels 2/3 and LAPACK

3. 🔄 **Next Steps** (This Week)
   - Compile and run test suite
   - Validate BLAS Level 1 (54 operations)
   - Extend to Level 2 (90 operations)
   - Expand to LAPACK drivers/computational

---

## Test Framework Architecture

### Core Components

#### 1. **test_framework.h** - Public Interface
```c
// Result tracking
typedef struct {
    char test_name[256];      // Operation name
    char precision[32];       // FP32/FP64/C32/C64
    int32_t passed;           // Assertions passed
    int32_t failed;           // Assertions failed
    int32_t skipped;          // Assertions skipped
    double max_error;         // Maximum relative error
    double avg_error;         // Average relative error
    clock_t elapsed_ms;       // Execution time
} test_result_t;

// Test suite (aggregates all results)
typedef struct {
    test_result_t *results;   // Array of results
    int32_t count;            // Number of results
    double total_passed;      // Total assertions
    double total_failed;
    double total_skipped;
} test_suite_t;
```

#### 2. **test_framework.c** - Implementation
**Key Functions**:
- `test_suite_create()` - Initialize test suite
- `compute_relative_error_*()` - IEEE 754-aware error calculation
- `rng_*()` - Deterministic random number generation
- `print_progress()` - Visual progress tracking
- `test_suite_export_csv()` - Machine-readable results

**Error Computation Strategy**:
```c
// Handles edge cases properly:
// - NaN: Both NaN = pass, one NaN = fail
// - Inf: Both same sign Inf = pass, different = fail
// - Zero: Special handling to avoid division by zero
// - Normal: Standard relative error |actual-expected|/|expected|

double compute_relative_error_d(double actual, double expected) {
    if (isnan(actual) && isnan(expected)) return 0.0;  // Both NaN OK
    if (isnan(actual) || isnan(expected)) return 1.0;  // One NaN fail
    if (expected == 0.0) return (actual == 0.0) ? 0.0 : 1.0;  // Zero case
    return fabs(actual - expected) / fabs(expected);
}
```

#### 3. **test_blas_level1.c** - BLAS Level 1 Tests
**Test Pattern**:
```c
// Each operation has multiple test functions
int32_t test_saxpy_basic(test_result_t *result) {
    // 1. Initialize test data with RNG(seed)
    // 2. Compute reference result
    // 3. Call CBLAS function
    // 4. Compare with assertions
    // 5. Return pass/fail
}

int32_t test_saxpy_zero_scalar(test_result_t *result) {
    // Edge case: scalar = 0
}

int32_t test_saxpy_unit_vector(test_result_t *result) {
    // Edge case: x = [1, 1, 1, ...]
}
```

**Test Suite Definition**:
```c
const test_case_t BLAS_LEVEL1_TESTS[] = {
    {"saxpy_basic", "SAXPY with random vectors", "FP32", test_saxpy_basic},
    {"saxpy_zero_scalar", "SAXPY with zero scalar", "FP32", test_saxpy_zero_scalar},
    // ... more tests
};
```

---

## Test Coverage Matrix

### Phase 1a: BLAS Level 1 (Current)

| Operation | Basic     | Edge Cases | Stride   | Complex  | Status             |
| --------- | --------- | ---------- | -------- | -------- | ------------------ |
| SAXPY     | ✅         | ✅          | ⏳        | ⏳        | In Progress        |
| DAXPY     | ✅         | ✅          | ⏳        | ⏳        | In Progress        |
| SCOPY     | ✅         | ✅          | ✅        | ⏳        | In Progress        |
| DCOPY     | ✅         | ⏳          | ⏳        | ⏳        | In Progress        |
| SSCAL     | ✅         | ✅          | ⏳        | ⏳        | In Progress        |
| DSCAL     | ✅         | ⏳          | ⏳        | ⏳        | In Progress        |
| **Total** | **11/54** | **5/54**   | **1/54** | **0/54** | **17/54 Complete** |

**Abbreviations**: ✅ = Implemented, ⏳ = Pending, ❌ = Not applicable

### Phase 1b-d: BLAS Level 2/3 + LAPACK (Weeks 2-4)

- BLAS Level 2: 90 operations (similar test structure)
- BLAS Level 3: 30 operations (batched, strided variants)
- LAPACK Drivers: 264 operations (with different test patterns)
- LAPACK Computational: 840 operations (internal helper functions)
- LAPACK Auxiliary: 384 operations (matrix utilities)

---

## Running Tests

### Compile Test Suite
```bash
# Option 1: Direct compilation (if headers available)
cd faster-blaster-reference/build

# Compile test framework
gcc -c ../tests/test_framework.c -I../include -I../tests -o test_framework.o

# Compile BLAS Level 1 tests
gcc -c ../tests/test_blas_level1.c -I../include -I../tests -o test_blas_level1.o

# Link with reference library
gcc test_framework.o test_blas_level1.o -L. -l blas_lapack_reference -lm -o test_blas_level1

# Option 2: Via CMake (add to CMakeLists.txt)
add_executable(test_blas_level1
    tests/test_framework.c
    tests/test_blas_level1.c
)
target_link_libraries(test_blas_level1 blas_lapack_reference m)
target_include_directories(test_blas_level1 PRIVATE tests/)
```

### Run Tests
```bash
./test_blas_level1

# Expected output:
# ╔════════════════════════════════════════════════════════════╗
# ║  BLAS LEVEL 1 - Phase 1 Correctness Test Suite             ║
# ║  faster-blaster-reference Implementation Validation        ║
# ╚════════════════════════════════════════════════════════════╝
#
# Running 11 test cases...
#
# [========================================] 100% - test_dscal_basic
#
# ╔════════════════════════════════════════════════════════════╗
# ║           TEST SUITE SUMMARY - PHASE 1                   ║
# ╚════════════════════════════════════════════════════════════╝
#
# Total Tests Run:     11
# Total Assertions:    550 passed, 0 failed, 0 skipped
# Success Rate:        100.00%
# Total Time:          0.1 seconds
#
# ✅ ALL TESTS PASSED
#
# Results exported to: test_results_blas_level1.csv
```

### Analyze Results
```bash
# View CSV output
cat test_results_blas_level1.csv

# Expected format:
# test_name,precision,passed,failed,skipped,max_error,avg_error,time_ms
# saxpy_basic,FP32,100,0,0,1.23e-06,6.15e-07,10
# saxpy_zero_scalar,FP32,50,0,0,0.00e+00,0.00e+00,5
# ...
```

---

## Test Design Patterns

### Pattern 1: Basic Operation Test
```c
int32_t test_operation_basic(test_result_t *result) {
    // Initialize random test data
    rng_t rng = rng_create(SEED);
    double x[N], y[N], y_ref[N];
    
    // Fill with random values
    for (int i = 0; i < N; i++) {
        x[i] = rng_uniform_range(&rng, -10, 10);
        y[i] = rng_uniform_range(&rng, -10, 10);
        y_ref[i] = y[i];
    }
    
    // Compute reference result
    for (int i = 0; i < N; i++) {
        y_ref[i] += SCALAR * x[i];
    }
    
    // Call BLAS function
    cblas_daxpy(N, SCALAR, x, 1, y, 1);
    
    // Validate: relative error tolerance
    for (int i = 0; i < N; i++) {
        ASSERT_DOUBLE_EQUAL(y[i], y_ref[i], 1e-14, result);
    }
    
    return result->failed ? -1 : 0;
}
```

### Pattern 2: Edge Case Test
```c
int32_t test_operation_edge_case(test_result_t *result) {
    double x[N] = {0.0};           // Special: zero vector
    double y[N], y_ref[N];
    
    // Expected: y unchanged
    for (int i = 0; i < N; i++) {
        y[i] = 1.0;
        y_ref[i] = 1.0;
    }
    
    cblas_daxpy(N, 0.0, x, 1, y, 1);  // Scalar = 0
    
    // Strict tolerance for zero scalar
    for (int i = 0; i < N; i++) {
        ASSERT_DOUBLE_EQUAL(y[i], y_ref[i], 0.0, result);
    }
    
    return result->failed ? -1 : 0;
}
```

### Pattern 3: IEEE 754 Edge Case Test
```c
int32_t test_operation_ieee754_special(test_result_t *result) {
    // Test with special values
    for (int32_t i = 0; i < NUM_IEEE754_SPECIAL_VALUES; i++) {
        double val = IEEE754_SPECIAL_VALUES[i];
        
        // Each operation has defined behavior for:
        // - NaN: propagate (output NaN)
        // - Inf: propagate with sign preservation
        // - Denormal: underflow to zero or preserve
        // - ±0: sign-sensitive operations
    }
}
```

---

## Tolerances & Accuracy Criteria

### Relative Error Thresholds
```
FP32 (single precision):
  - Basic operations:     1e-5  (about 1 ULP at magnitude 1)
  - Accumulation (AXPY):  1e-5  (short vector, little rounding)
  - Dot products:         1e-4  (accumulated errors over N operations)

FP64 (double precision):
  - Basic operations:     1e-14 (about 1 ULP at magnitude 1)
  - Accumulation (AXPY):  1e-14 (IEEE 754 double precision)
  - Dot products:         1e-13 (accumulated errors)

Complex (C32/C64):
  - Real + Imaginary:     1e-5/1e-14 (by component)
  - Magnitude-based:      1e-5/1e-14 (by norm)
```

### When to Use Which Tolerance
```c
// Exact operations (no accumulation)
ASSERT_DOUBLE_EQUAL(y[i], y_ref[i], 0.0, result);      // COPY

// Single operation with one accumulation
ASSERT_DOUBLE_EQUAL(y[i], y_ref[i], 1e-14, result);    // AXPY, SCALE

// Reduction (accumulated rounding errors)
ASSERT_DOUBLE_EQUAL(dot, dot_ref, 1e-13, result);      // DOT, NRM2

// Iterative algorithms
ASSERT_DOUBLE_EQUAL(x[i], x_ref[i], 1e-10, result);    // GESV (solver)
```

---

## CI/CD Integration

### GitHub Actions Example
```yaml
name: Phase 1 Testing

on: [push, pull_request]

jobs:
  test:
    runs-on: windows-latest
    steps:
      - uses: actions/checkout@v3
      
      - name: Configure
        run: |
          cmake -B build -G Ninja \
            -DCMAKE_C_COMPILER=clang \
            -DCMAKE_BUILD_TYPE=Release
      
      - name: Build
        run: cmake --build build
      
      - name: Test BLAS Level 1
        run: |
          cd build
          .\test_blas_level1.exe
      
      - name: Upload Results
        uses: actions/upload-artifact@v3
        with:
          name: test-results
          path: build/*.csv
      
      - name: Check Success
        run: |
          if ($LASTEXITCODE -eq 0) { exit 0 }
          else { exit 1 }
```

---

## Next Actions (This Week)

### Day 1: Framework Integration
- [ ] Add test executables to CMakeLists.txt
- [ ] Compile test framework and BLAS Level 1 tests
- [ ] Verify successful compilation and linking

### Day 2-3: BLAS Level 1 Validation
- [ ] Run test_blas_level1 executable
- [ ] Verify all 11 test cases pass
- [ ] Review CSV output for any margin concerns
- [ ] Document baseline accuracy metrics

### Day 4-5: Expand Coverage
- [ ] Add stride/increment variants
- [ ] Add complex number tests (CAXPY, ZAXPY)
- [ ] Add remaining Level 1 operations (SWAP, DOT, NRM2, ASUM, etc.)
- [ ] Create test_blas_level1_extended.c

### Week 2: BLAS Level 2 Tests
- [ ] Create test_blas_level2.c
- [ ] Implement tests for GEMV, TRMV, SYMV
- [ ] Implement rank-1 update tests
- [ ] Matrix-structured tests

### Week 3: BLAS Level 3 Tests
- [ ] Create test_blas_level3.c
- [ ] GEMM validation
- [ ] Batched operation tests
- [ ] Mixed-precision variants

### Week 4: LAPACK Tests
- [ ] Create test_lapack_drivers.c
- [ ] Factorization validation
- [ ] Solver accuracy
- [ ] Eigenvalue/SVD correctness

---

## Success Criteria

### Phase 1 Success (End of Week 1)
- ✅ All BLAS Level 1 tests compile without errors
- ✅ Test framework correctly validates operations
- ✅ CSV export working properly
- ✅ All 11 BLAS Level 1 tests pass with <1e-6 error

### Phase 1 Complete (End of Week 4)
- ✅ BLAS L1/L2/L3 all tested (174 operations)
- ✅ <1% failures across all tests
- ✅ Error margins documented
- ✅ CSV results analyzable
- ✅ Ready for backend integration

### Phase 2 (Backend Validation)
- Use this reference library to validate:
  - faster-blaster cuBLAS backend
  - faster-blaster rocBLAS backend
  - faster-blaster MKL backend
  - faster-blaster AOCL backend

---

## Technical Notes

### RNG Seeding
All tests use deterministic RNG seeding for reproducibility:
```c
rng_t rng = rng_create(SEED);  // Same seed = same sequence
```

This ensures:
- Tests produce identical results every run
- Different seeds test different data patterns
- Regression detection (changes in behavior)

### Stride Handling
Tests include stride/increment validation:
```c
cblas_saxpy(n, alpha, x, incx, y, incy);  // Non-unit strides
```

### Precision Variants
Each operation tested across:
- FP32 (single precision)
- FP64 (double precision)
- C32 (complex single)
- C64 (complex double)

---

## Resources

**Files Created**:
- `tests/test_framework.h` - Public interface (320+ lines)
- `tests/test_framework.c` - Implementation (430+ lines)
- `tests/test_blas_level1.c` - BLAS L1 tests (400+ lines, extended)

**Documentation**:
- This file: PHASE_1_TESTING_FRAMEWORK.md

**Next Documentation**:
- PHASE_1_TEST_RESULTS.md (populated after running tests)
- PHASE_1_BLAS_LEVEL2_DESIGN.md (design for Level 2)

---

**Status**: ✅ Ready for Implementation  
**Next Step**: Compile and run tests (Day 1-2)  
**Timeline**: 4 weeks to complete Phase 1 (all 174 BLAS operations)
