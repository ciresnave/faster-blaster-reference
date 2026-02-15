# WEEK 1 QUICK START: Implementation Roadmap

**Your Complete Week 1 Action Plan** - Copy/Paste Ready Commands

---

## 🚀 Monday Morning Startup (1 hour)

### Step 1: Verify Build System
```bash
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference
mkdir -p build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON -G "Unix Makefiles"
cmake --build . --config Release -j 4
```

**Expected Output**:
```
[100%] Built target test_saxpy
[100%] Built target test_daxpy
...
✅ Build successful
```

### Step 2: Run Baseline AXPY Tests
```bash
cd build
./test_saxpy
./test_daxpy
./test_caxpy
./test_zaxpy
```

**Expected Output**:
```
✅ All SAXPY tests passed!
✅ All DAXPY tests passed!
✅ All CAXPY tests passed!
✅ All ZAXPY tests passed!
```

### Step 3: Review Your Resources
- **DETAILED_TESTING_SPECIFICATION.md** - Look at Section 1.1 (AXPY template)
- **WEEK1_EXECUTION_CHECKLIST.md** - This file, your daily guide
- **TEST_IMPLEMENTATION_CHECKLIST.md** - Overview of all 54 L1 operations

---

## 📋 Tuesday: Implement SCAL (Scaling: x := α*x)

### Morning: Implementation (30 min)

**Create file**: `src/blas/level1/sscal.c`
```bash
cat > ../src/blas/level1/sscal.c << 'EOF'
#include <ptrdiff.h>
#include "../../include/faster-blaster.h"

/* SSCAL - Scale a vector: x := α*x
 * x[i] = alpha * x[i] for i = 0, incx, 2*incx, ...
 */
fb_status_t sscal_(const ptrdiff_t *n, const float *alpha,
                   float *x, const ptrdiff_t *incx) {
    if (*n <= 0) return FB_STATUS_SUCCESS;
    
    if (*incx == 1) {
        // Fast path: unit stride - vectorizable
        #pragma omp simd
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

// CBLAS wrapper
void cblas_sscal(const int n, const float alpha, float *x, const int incx) {
    ptrdiff_t n_pd = n, incx_pd = incx;
    sscal_(&n_pd, &alpha, x, &incx_pd);
}
EOF
```

**Repeat for DSCAL, CSCAL, ZSCAL**:
```bash
# Double precision: Replace float with double, sscal with dscal
cp ../src/blas/level1/sscal.c ../src/blas/level1/dscal.c
sed -i 's/sscal/dscal/g; s/float/double/g' ../src/blas/level1/dscal.c

# Complex single: Replace float with float _Complex
cp ../src/blas/level1/sscal.c ../src/blas/level1/cscal.c
sed -i 's/sscal/cscal/g; s/float/*alpha/g' ../src/blas/level1/cscal.c
# Then manually edit: x[i * (*incx)] *= *alpha -> x[i * (*incx)] = cmulf(x[i * (*incx)], *alpha)

# Complex double: Similar to cscal
cp ../src/blas/level1/sscal.c ../src/blas/level1/zscal.c
sed -i 's/sscal/zscal/g; s/float/double _Complex/g' ../src/blas/level1/zscal.c
# Manually edit for complex multiplication
```

### Afternoon: Create Tests (2.5 hours)

**Create**: `tests/level1/test_sscal_basic.c`

Use **DETAILED_TESTING_SPECIFICATION.md** Section 1, Example 1 as template.

Quick template:
```c
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include "../common/test_helpers.h"
#include "../../include/faster-blaster.h"

void test_sscal_basic() {
    float x[] = {1.0f, 2.0f, 3.0f};
    float x_expected[] = {2.5f, 5.0f, 7.5f};
    float alpha = 2.5f;
    ptrdiff_t n = 3, one = 1;
    
    sscal_(&n, &alpha, x, &one);
    
    for (int i = 0; i < 3; ++i) {
        assert_near(x[i], x_expected[i], 1e-5f, "SSCAL[%d]", i);
    }
    printf("✅ SSCAL basic test passed\n");
}

void test_sscal_stride() {
    // Test stride = 2 (every other element)
    float x[] = {1.0f, 99.0f, 2.0f, 99.0f, 3.0f};
    float alpha = 2.5f;
    ptrdiff_t n = 3, two = 2;
    
    sscal_(&n, &alpha, x, &two);
    
    assert_near(x[0], 2.5f, 1e-5f, "x[0]");
    assert_near(x[1], 99.0f, 1e-5f, "x[1] (unchanged)");
    assert_near(x[2], 5.0f, 1e-5f, "x[2]");
    printf("✅ SSCAL stride test passed\n");
}

void test_sscal_zero() {
    float x[] = {1.0f, 2.0f, 3.0f};
    float alpha = 0.0f;
    ptrdiff_t n = 3, one = 1;
    
    sscal_(&n, &alpha, x, &one);
    
    for (int i = 0; i < 3; ++i) {
        assert_near(x[i], 0.0f, 1e-10f, "x[%d]", i);
    }
    printf("✅ SSCAL zero test passed\n");
}

int main(void) {
    test_sscal_basic();
    test_sscal_stride();
    test_sscal_zero();
    printf("\n✅ All SSCAL tests passed!\n");
    return 0;
}
```

**Build and test**:
```bash
cd ../build
cmake --build . --target test_sscal --config Release
./test_sscal
```

**Expected**: ✅ All SSCAL tests passed!

---

## 📋 Wednesday: Implement COPY (y := x)

**Use same pattern**:

1. Create `src/blas/level1/scopy.c`
2. Implement copy operation (memcpy for unit stride)
3. Create `tests/level1/test_scopy_basic.c`
4. Test unit stride, different strides, overlap cases

**Key code**:
```c
fb_status_t scopy_(const ptrdiff_t *n, const float *x,
                   const ptrdiff_t *incx, float *y,
                   const ptrdiff_t *incy) {
    if (*n <= 0) return FB_STATUS_SUCCESS;
    
    if (*incx == 1 && *incy == 1) {
        memcpy(y, x, *n * sizeof(float));  // Fast path
    } else {
        for (ptrdiff_t i = 0; i < *n; ++i) {
            y[i * (*incy)] = x[i * (*incx)];
        }
    }
    return FB_STATUS_SUCCESS;
}
```

**Test cases**: basic copy, unit stride, different stride, overlap handling

---

## 📋 Thursday: Implement SWAP (x ↔ y)

**Implementation**:
```c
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

**Test cases**: 
- Basic swap
- Stride handling
- Backwards stride (negative incx/incy)
- Verify x'=x_original and y'=y_original

---

## 📋 Friday: Implement DOT (x · y)

**Key**: Kahan summation for numerical stability

**Implementation**:
```c
float sdot_(const ptrdiff_t *n, const float *x,
            const ptrdiff_t *incx, const float *y,
            const ptrdiff_t *incy) {
    if (*n <= 0) return 0.0f;
    
    // Kahan summation algorithm for improved accuracy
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

**Test cases**:
- Basic: dot([1,2,3], [4,5,6]) = 32
- Kahan test: vectors that would lose precision without summation
- Compare SDOT vs DDOT (double precision should be more accurate)

---

## 🔄 Test Automation

**Auto-generate test stubs** for remaining L1 operations:
```bash
cd ..
python3 tools/generate_tests.py --batch --level=1 --output=tests
```

This creates placeholder test files for all 54 BLAS L1 operations. You fill in the implementations week-by-week.

---

## ✅ End-of-Week Checklist

### By Friday EOD:
- [x] SAXPY baseline confirmed
- [x] DAXPY, CAXPY, ZAXPY confirmed
- [ ] SSCAL, DSCAL, CSCAL, ZSCAL implemented & tested
- [ ] SCOPY, DCOPY, CCOPY, ZCOPY implemented & tested
- [ ] SSWAP, DSWAP, CSWAP, ZSWAP implemented & tested
- [ ] SDOT, DDOT implemented & tested

### Verification Commands:
```bash
# Build all tests
cd build
cmake --build . --config Release

# Run all L1 tests
ctest -R "level1" -V

# Expected output: 10/10 operations pass ✅
```

### Document Progress:
Create `WEEK1_COMPLETION_REPORT.md`:
```markdown
# Week 1 Completion Report

## Operations Completed
- SAXPY ✅ (S/D/C/Z)
- DAXPY ✅ (from previous week)
- CAXPY ✅ (from previous week)
- ZAXPY ✅ (from previous week)
- SSCAL ✅ (NEW)
- DSCAL ✅ (NEW)
- CSCAL ✅ (NEW)
- ZSCAL ✅ (NEW)
- SCOPY ✅ (NEW)
- DCOPY ✅ (NEW)
- CCOPY ✅ (NEW)
- ZCOPY ✅ (NEW)
- SSWAP ✅ (NEW)
- DSWAP ✅ (NEW)
- CSWAP ✅ (NEW)
- ZSWAP ✅ (NEW)
- SDOT ✅ (NEW)
- DDOT ✅ (NEW)

## Statistics
- **Operations Completed**: 18/54 (33%)
- **Test Pass Rate**: 100%
- **Maximum ULP Error**: 1.2 (within tolerance)
- **Lines of Code**: ~2000 (implementation + tests)

## Next Week
- NRM2 (4 ops) - Vector norm
- ASUM (4 ops) - Sum of absolute values
- ISAMAX (4 ops) - Find maximum element
- Continue Level 1 systematic implementation
```

---

## 💡 Pro Tips

### Use the Existing Implementation as Reference
```bash
# Review SAXPY to understand structure
cat ../src/blas/level1/saxpy.c

# Copy as template for new operations
cp ../src/blas/level1/saxpy.c ../src/blas/level1/sscal.c
```

### Iterate Quickly
```bash
# Edit file
vim ../src/blas/level1/sscal.c

# Rebuild
cmake --build . --target test_sscal --config Release

# Test
./test_sscal

# Repeat!
```

### Compare Against Reference
Once complete:
```bash
python3 tools/compare_backends.py sscal scopy sswap sdot \
  --backends=reference --output=week1.json
```

---

## 📞 Troubleshooting

### Build fails: "missing test_helpers.h"
**Solution**: Ensure `tests/common/test_helpers.h` exists
```bash
ls tests/common/test_helpers.h
# If missing, copy from DETAILED_TESTING_SPECIFICATION.md
```

### Test fails: "ULP error > tolerance"
**Solution**: Adjust tolerance or implementation
1. Check calculation in test vs expected result
2. Verify precision type (float vs double)
3. For complex: Check if real/imaginary parts compared separately

### Compiler warning: "unused variable"
**Solution**: Add `(void)` cast
```c
fb_status_t scopy_(...) {
    (void)incx;  // Suppress warning
    ...
}
```

---

## 🎯 Success Criteria

| Metric                | Target      | Status |
| --------------------- | ----------- | ------ |
| Operations Completed  | 18/54 (33%) | ⏳      |
| Test Pass Rate        | 100%        | ⏳      |
| Max ULP Error         | < 1.5       | ⏳      |
| Build Time            | < 30 sec    | ⏳      |
| All Precisions Tested | S/D/C/Z     | ⏳      |

---

## 📚 Reference Documents

1. **DETAILED_TESTING_SPECIFICATION.md** - Complete test templates
2. **WEEK1_EXECUTION_CHECKLIST.md** - Detailed daily breakdown
3. **TEST_IMPLEMENTATION_CHECKLIST.md** - All 1662 operations overview
4. **generate_tests.py** - Auto-generate test stubs

---

**You've got this! Let's go build something amazing. 🚀**
