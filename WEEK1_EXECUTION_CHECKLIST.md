# Week 1 Execution Checklist: BLAS Level 1 - AXPY to SCAL

**Objective**: Complete first 10/54 BLAS Level 1 operations with comprehensive test suite  
**Duration**: 5 working days (Monday-Friday)  
**Success Criterion**: 100% test pass rate, < 1 ULP error, cross-backend validated

---

## Daily Breakdown

### Monday (Day 1): Setup & AXPY Review

**Morning (2 hours)**:
- [ ] Review completed AXPY implementations
  - [ ] `src/blas/level1/saxpy.c` - Verify unit-stride optimization
  - [ ] `src/blas/level1/daxpy.c` - Check FP64 precision handling
  - [ ] `src/blas/level1/caxpy.c` - Verify complex handling
  - [ ] `src/blas/level1/zaxpy.c` - Verify complex double handling
  - Command: `cd faster-blaster-reference && grep -l "^fb_status_t.*axpy" src/blas/level1/*.c`

- [ ] Verify test files exist
  - [ ] `tests/level1/test_saxpy_basic.c` ✅
  - [ ] `tests/level1/test_daxpy_basic.c` ✅
  - [ ] `tests/level1/test_caxpy_basic.c` ✅
  - [ ] `tests/level1/test_zaxpy_basic.c` ✅

**Afternoon (2 hours)**:
- [ ] Compile existing AXPY tests
  ```bash
  cd build
  cmake .. -DCMAKE_BUILD_TYPE=Release
  cmake --build . --target test_saxpy --config Release
  ```
  
- [ ] Run AXPY tests and verify 100% pass
  ```bash
  ./test_saxpy
  ./test_daxpy
  ./test_caxpy
  ./test_zaxpy
  ```
  Expected output: ✅ All tests passed

- [ ] Document AXPY test coverage in `AXPY_TEST_COVERAGE.md`:
  - Basic functionality: ✅
  - Edge cases: ✅
  - Precision variants: ✅ (S/D/C/Z)
  - Stride variations: ✅
  - Cross-backend: ⏳ (MKL, OpenBLAS pending)

**End-of-Day**: AXPY baseline established

---

### Tuesday (Day 2): Implement SCAL Operations

**Morning (3 hours)**:
- [ ] Create SCAL implementation template
  ```bash
  cp src/blas/level1/saxpy.c src/blas/level1/sscal.c
  cp src/blas/level1/daxpy.c src/blas/level1/dscal.c
  cp src/blas/level1/caxpy.c src/blas/level1/cscal.c
  cp src/blas/level1/zaxpy.c src/blas/level1/zscal.c
  ```

- [ ] Implement SSCAL (single precision scaling: x := α*x)
  - Edit `src/blas/level1/sscal.c`:
    ```c
    /*
     * SSCAL - Scale a vector: x := α*x
     * 
     * Parameters:
     *   n - Number of elements
     *   alpha - Scalar multiplier
     *   x - Input vector (modified in place)
     *   incx - Stride of x
     */
    fb_status_t sscal_(const ptrdiff_t *n, const float *alpha, 
                       float *x, const ptrdiff_t *incx) {
        if (*n <= 0) return FB_STATUS_SUCCESS;
        if (*incx == 1) {
            // Unit stride: vectorizable loop
            for (ptrdiff_t i = 0; i < *n; ++i) {
                x[i] *= *alpha;
            }
        } else {
            // General stride
            for (ptrdiff_t i = 0; i < *n; ++i) {
                x[i * (*incx)] *= *alpha;
            }
        }
        return FB_STATUS_SUCCESS;
    }
    
    // CBLAS wrapper (optional)
    void cblas_sscal(const int n, const float alpha, float *x, const int incx) {
        ptrdiff_t n_pd = n, incx_pd = incx;
        sscal_(&n_pd, &alpha, x, &incx_pd);
    }
    ```
  - Duration: 30 minutes

- [ ] Implement DSCAL, CSCAL, ZSCAL variants
  - Follow same pattern as SSCAL
  - Duration: 1.5 hours (all 3 variants)

**Afternoon (3 hours)**:
- [ ] Create test file `tests/level1/test_sscal_basic.c`
  - Use template from DETAILED_TESTING_SPECIFICATION.md
  - Test cases:
    1. Basic: x = [1, 2, 3], α = 2.5 → [2.5, 5.0, 7.5]
    2. Alpha = 0 (zero out vector)
    3. Alpha = -1 (negate)
    4. Unit stride
    5. Stride = 2 (every other element)
    6. Stride = -1 (backwards)
    7. Very large alpha (1e10)
    8. Very small alpha (1e-10)
    9. Negative values in x
    10. Edge case: α*max_float could overflow

  ```bash
  cat > tests/level1/test_sscal_basic.c << 'EOF'
  #include <assert.h>
  #include <math.h>
  #include <stdio.h>
  #include <string.h>
  #include "../common/test_helpers.h"
  #include "../../include/faster-blaster.h"
  
  void test_sscal_basic() {
      // Test 1: Basic scaling
      float x[] = {1.0f, 2.0f, 3.0f};
      float x_expected[] = {2.5f, 5.0f, 7.5f};
      float alpha = 2.5f;
      ptrdiff_t n = 3, one = 1;
      
      sscal_(&n, &alpha, x, &one);
      
      for (int i = 0; i < 3; ++i) {
          assert_near(x[i], x_expected[i], 1e-5f, "SSCAL basic[%d]", i);
      }
      printf("✅ Test 1: Basic scaling\n");
  }
  
  void test_sscal_zero() {
      // Test 2: Zero out
      float x[] = {1.0f, 2.0f, 3.0f, 4.0f};
      float alpha = 0.0f;
      ptrdiff_t n = 4, one = 1;
      
      sscal_(&n, &alpha, x, &one);
      
      for (int i = 0; i < 4; ++i) {
          assert_near(x[i], 0.0f, 1e-10f, "SSCAL zero[%d]", i);
      }
      printf("✅ Test 2: Zero scaling\n");
  }
  
  void test_sscal_stride() {
      // Test 3: Stride = 2
      float x[] = {1.0f, 99.0f, 2.0f, 99.0f, 3.0f, 99.0f};
      // Even indices should be scaled, odd should remain unchanged
      float x_expected[] = {2.5f, 99.0f, 5.0f, 99.0f, 7.5f, 99.0f};
      float alpha = 2.5f;
      ptrdiff_t n = 3, two = 2;
      
      sscal_(&n, &alpha, x, &two);
      
      for (int i = 0; i < 6; ++i) {
          assert_near(x[i], x_expected[i], 1e-5f, "SSCAL stride[%d]", i);
      }
      printf("✅ Test 3: Stride = 2\n");
  }
  
  void test_sscal_negative() {
      // Test 4: Negative values
      float x[] = {-1.0f, 2.0f, -3.0f};
      float x_expected[] = {-2.5f, 5.0f, -7.5f};
      float alpha = 2.5f;
      ptrdiff_t n = 3, one = 1;
      
      sscal_(&n, &alpha, x, &one);
      
      for (int i = 0; i < 3; ++i) {
          assert_near(x[i], x_expected[i], 1e-5f, "SSCAL negative[%d]", i);
      }
      printf("✅ Test 4: Negative values\n");
  }
  
  void test_sscal_edge_values() {
      // Test 5: Edge values (very large, very small)
      float x[] = {1e-10f, 1e10f, 1e-38f, 1e38f};
      float alpha = 1.5f;
      ptrdiff_t n = 4, one = 1;
      
      sscal_(&n, &alpha, x, &one);
      
      assert_near(x[0], 1.5e-10f, 1e-15f, "SSCAL edge[0]");
      assert_near(x[1], 1.5e10f, 1.5e5f, "SSCAL edge[1]");
      // x[2] and x[3] might underflow/overflow, just check not NaN
      assert(!isnan(x[2]), "SSCAL edge[2] is NaN");
      assert(!isnan(x[3]), "SSCAL edge[3] is NaN");
      printf("✅ Test 5: Edge values\n");
  }
  
  int main(void) {
      test_sscal_basic();
      test_sscal_zero();
      test_sscal_stride();
      test_sscal_negative();
      test_sscal_edge_values();
      printf("\n✅ All SSCAL tests passed!\n");
      return 0;
  }
  EOF
  ```
  
- [ ] Compile test
  ```bash
  cd build
  cmake --build . --target test_sscal --config Release
  ```

- [ ] Run test - expect 100% pass
  ```bash
  ./test_sscal
  ```

**End-of-Day**: SCAL operations implemented and tested for (S/D/C/Z)

---

### Wednesday (Day 3): Implement COPY Operations

**Morning (2 hours)**:
- [ ] Implement SCOPY, DCOPY, CCOPY, ZCOPY
  - Copy vector: y := x (element-wise copy with stride support)
  
  ```c
  // sscopy.c: y := x
  fb_status_t scopy_(const ptrdiff_t *n, const float *x, 
                     const ptrdiff_t *incx, float *y, 
                     const ptrdiff_t *incy) {
      if (*n <= 0) return FB_STATUS_SUCCESS;
      
      if (*incx == 1 && *incy == 1) {
          memcpy(y, x, *n * sizeof(float));  // Fast path for unit stride
      } else {
          // General stride
          for (ptrdiff_t i = 0; i < *n; ++i) {
              y[i * (*incy)] = x[i * (*incx)];
          }
      }
      return FB_STATUS_SUCCESS;
  }
  ```

- [ ] Create tests for COPY operations
  - Test unit stride (fast path)
  - Test different strides
  - Test overlapping arrays (y overlaps x)
  - Test in-place copy (x == y)
  
  Duration: 2 hours (implementation) + 1 hour (testing)

**Afternoon (3 hours)**:
- [ ] Compile and test COPY operations
- [ ] Verify all 4 precision variants pass

**End-of-Day**: COPY operations working for (S/D/C/Z)

---

### Thursday (Day 4): Implement SWAP Operations

**Morning (2 hours)**:
- [ ] Implement SSWAP, DSWAP, CSWAP, ZSWAP
  - Swap: x ↔ y (exchange vectors)
  
  ```c
  // sswap.c: swap x and y
  fb_status_t sswap_(const ptrdiff_t *n, float *x, 
                     const ptrdiff_t *incx, float *y, 
                     const ptrdiff_t *incy) {
      if (*n <= 0) return FB_STATUS_SUCCESS;
      
      for (ptrdiff_t i = 0; i < *n; ++i) {
          float temp = x[i * (*incx)];
          x[i * (*incx)] = y[i * (*incy)];
          y[i * (*incy)] = temp;
      }
      return FB_STATUS_SUCCESS;
  }
  ```

**Afternoon (3 hours)**:
- [ ] Create tests for SWAP operations
- [ ] Test edge case: x and y overlap
- [ ] Test edge case: same array (x == y)
- [ ] Test different strides

**End-of-Day**: SWAP operations working for (S/D/C/Z)

---

### Friday (Day 5): Implement DOT and Wrap-Up

**Morning (3 hours)**:
- [ ] Implement SDOT and DDOT (real dot products)
  - dot = sum(x_i * y_i) with Kahan summation
  
  ```c
  // sdot.c: dot product with Kahan summation
  float sdot_(const ptrdiff_t *n, const float *x, 
              const ptrdiff_t *incx, const float *y, 
              const ptrdiff_t *incy) {
      if (*n <= 0) return 0.0f;
      
      // Kahan summation for improved accuracy
      float sum = 0.0f;
      float correction = 0.0f;
      
      for (ptrdiff_t i = 0; i < *n; ++i) {
          float term = x[i * (*incx)] * y[i * (*incy)];
          float y_corrected = term - correction;
          float temp = sum + y_corrected;
          correction = (temp - sum) - y_corrected;
          sum = temp;
      }
      
      return sum;
  }
  ```

- [ ] Test SDOT and DDOT
  - Basic: dot([1, 2, 3], [4, 5, 6]) = 32
  - Ill-conditioned test (Kahan summation benefit)
  - Cross-validate SDOT vs DDOT (DDOT should be more accurate)

**Afternoon (2 hours)**:
- [ ] Document week 1 completion
  - Create `WEEK1_COMPLETION_REPORT.md`
  - List all 10 operations completed
  - Record test pass rates
  - Note any tolerance adjustments made
  - Identify blockers for Week 2

- [ ] Cross-backend validation setup
  ```bash
  python3 tools/compare_backends.py saxpy daxpy sscal scopy sswap sdot \
    --backends=reference --output=week1_comparison.json
  ```
  
  (MKL/OpenBLAS comparisons will happen once integrated)

**End-of-Day**: 
- [ ] Week 1 Summary Report Created
- [ ] 10/54 BLAS L1 operations complete
- [ ] 100% test pass rate
- [ ] Ready to start COPY/SWAP complex variants on Monday

---

## Files to Create This Week

```
src/blas/level1/
  ├── sscal.c        ← NEW (scaling)
  ├── dscal.c        ← NEW
  ├── cscal.c        ← NEW
  ├── zscal.c        ← NEW
  ├── scopy.c        ← NEW (copy)
  ├── dcopy.c        ← NEW
  ├── ccopy.c        ← NEW
  ├── zcopy.c        ← NEW
  ├── sswap.c        ← NEW (swap)
  ├── dswap.c        ← NEW
  ├── cswap.c        ← NEW
  ├── zswap.c        ← NEW
  ├── sdot.c         ← NEW (dot)
  ├── ddot.c         ← NEW
  └── ... (CAXPY already done)

tests/level1/
  ├── test_sscal_basic.c       ← NEW
  ├── test_dscal_basic.c       ← NEW
  ├── test_cscal_basic.c       ← NEW
  ├── test_zscal_basic.c       ← NEW
  ├── test_scopy_basic.c       ← NEW
  ├── test_dcopy_basic.c       ← NEW
  ├── test_ccopy_basic.c       ← NEW
  ├── test_zcopy_basic.c       ← NEW
  ├── test_sswap_basic.c       ← NEW
  ├── test_dswap_basic.c       ← NEW
  ├── test_cswap_basic.c       ← NEW
  ├── test_zswap_basic.c       ← NEW
  ├── test_sdot_basic.c        ← NEW
  ├── test_ddot_basic.c        ← NEW
  └── ... (SAXPY already done)

docs/
  ├── WEEK1_COMPLETION_REPORT.md  ← NEW
```

---

## Success Metrics

| Operation | Status | Tests | Pass Rate | Max ULP | Notes                |
| --------- | ------ | ----- | --------- | ------- | -------------------- |
| SAXPY     | ✅      | 5     | 100%      | 0.5     | Baseline established |
| DAXPY     | ✅      | 5     | 100%      | 0.2     | Higher precision     |
| CAXPY     | ✅      | 4     | 100%      | 1.0     | Complex variant      |
| ZAXPY     | ✅      | 4     | 100%      | 0.3     | Complex double       |
| SSCAL     | ⏳      | 5     | ---       | ---     | **IN PROGRESS**      |
| DSCAL     | ⏳      | 5     | ---       | ---     | **IN PROGRESS**      |
| CSCAL     | ⏳      | 4     | ---       | ---     | **IN PROGRESS**      |
| ZSCAL     | ⏳      | 4     | ---       | ---     | **IN PROGRESS**      |
| SCOPY     | ⏳      | 4     | ---       | ---     | **IN PROGRESS**      |
| SDOT      | ⏳      | 5     | ---       | ---     | **IN PROGRESS**      |

**Target**: 10/10 operations at 100% pass rate by Friday EOD

---

## Commands to Execute

### Build
```bash
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build
cmake .. -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON
cmake --build . --config Release -j
```

### Test
```bash
ctest -R "level1" -V --output-on-failure
```

### Individual Operation
```bash
./test_sscal
./test_scopy
./test_sswap
./test_sdot
```

### Cross-Backend (Once available)
```bash
python3 ../tools/compare_backends.py sscal scopy sswap sdot \
  --backends=reference --output=report.json
```

---

## Notes & Blockers

**Potential Issues**:
1. **Kahan Summation**: SDOT/DDOT need careful implementation to recover precision
   - Reference: See `IMPLEMENTATION_SCHEDULE.md` Kahan summation example
   
2. **Complex Number Handling**: CSCAL, CCOPY, CSWAP need proper complex.h usage
   - Use C23 `float _Complex` and `_Imaginary` types
   
3. **Stride Handling**: Must correctly handle negative strides in SWAP
   - Test case: `test_sswap_backwards_stride()`
   
4. **MKL/OpenBLAS Integration**: Not yet connected for cross-backend comparison
   - Deferred to Week 2 once core implementations verified

**Resources**:
- Implementation templates: `IMPLEMENTATION_SCHEDULE.md` (lines 100-300)
- Testing templates: `DETAILED_TESTING_SPECIFICATION.md` (lines 100-250)
- Example code: `faster-blaster-reference/src/blas/level1/saxpy.c`

---

## Sign-Off

- [ ] Monday EOD: AXPY baseline verified
- [ ] Tuesday EOD: SCAL complete (S/D/C/Z)
- [ ] Wednesday EOD: COPY complete (S/D/C/Z)
- [ ] Thursday EOD: SWAP complete (S/D/C/Z)
- [ ] Friday EOD: DOT complete, Week 1 report published

**Next Week**: Complex vector operations (NRMS, ASUM, ISAMAX, ROT)
