# 🎯 Phase 0 Day 3 Getting Started - SAXPY Implementation Guide

**Objective**: Implement SAXPY (Single Precision A·X Plus Y) as the first BLAS Level 1 operation  
**Time**: ~45 minutes  
**Difficulty**: Beginner (simple loop, stride handling)  
**Expected Outcome**: 1 BLAS operation with IEEE 754 float + double variants

---

## 📋 What is SAXPY?

**Mathematical Definition**:
```
y := α*x + y
```

**BLAS Notation**: 
- S: Single precision (32-bit float)
- A: (not relevant for this operation)
- X: Input vector x
- PY: Plus vector y (modified in-place)

**Practical Example**:
```
α = 2.0
x = [1.0, 2.0, 3.0]
y = [1.0, 2.0, 3.0]

Result: y = [2*1+1, 2*2+2, 2*3+3] = [3.0, 6.0, 9.0]
```

---

## 🏗️ Implementation Steps

### Step 1: Create Source File

**File**: `src/blas/level1/saxpy.c`

```c
#include <stdio.h>
#include <stddef.h>
#include <math.h>

/**
 * @file saxpy.c
 * @brief Single precision SAXPY: y := α*x + y
 * 
 * Implements both Fortran-compatible and CBLAS interfaces.
 * Supports arbitrary strides (including negative strides).
 */

/* ============================================================================
 * FORTRAN INTERFACE (Netlib BLAS convention)
 * ============================================================================
 * Called as: CALL SAXPY(N, ALPHA, X, INCX, Y, INCY)
 * In C: saxpy_(&n, &alpha, x, &incx, y, &incy)
 */

void saxpy_(
    const int* n,           /* Vector length */
    const float* alpha,     /* Scalar multiplier (pass-by-reference for Fortran) */
    const float* x,         /* Input vector x */
    const int* incx,        /* Stride for x (e.g., 1 for contiguous, 2 for every other) */
    float* y,               /* Output vector y (modified in-place) */
    const int* incy         /* Stride for y */
)
{
    /* Validate parameters */
    if (n == NULL || *n <= 0) return;
    if (alpha == NULL || x == NULL || y == NULL) return;
    if (incx == NULL || incy == NULL) return;
    
    int len = *n;
    float a = *alpha;
    int ix = 0, iy = 0;
    
    /* Main loop with stride support */
    for (int i = 0; i < len; i++) {
        y[iy] = a * x[ix] + y[iy];
        ix += *incx;
        iy += *incy;
    }
}

/* ============================================================================
 * CBLAS INTERFACE (C convention)
 * ============================================================================
 * Called as: cblas_saxpy(n, alpha, x, incx, y, incy)
 * All parameters pass-by-value (except array pointers)
 */

void cblas_saxpy(
    const int n,
    const float alpha,
    const float* x,
    const int incx,
    float* y,
    const int incy
)
{
    saxpy_(&n, &alpha, x, &incx, y, &incy);
}

/* ============================================================================
 * DOUBLE PRECISION VARIANT (DAXPY)
 * ============================================================================
 * Identical logic but for 64-bit double precision
 */

void daxpy_(
    const int* n,
    const double* alpha,
    const double* x,
    const int* incx,
    double* y,
    const int* incy
)
{
    if (n == NULL || *n <= 0) return;
    if (alpha == NULL || x == NULL || y == NULL) return;
    if (incx == NULL || incy == NULL) return;
    
    int len = *n;
    double a = *alpha;
    int ix = 0, iy = 0;
    
    for (int i = 0; i < len; i++) {
        y[iy] = a * x[ix] + y[iy];
        ix += *incx;
        iy += *incy;
    }
}

void cblas_daxpy(
    const int n,
    const double alpha,
    const double* x,
    const int incx,
    double* y,
    const int incy
)
{
    daxpy_(&n, &alpha, x, &incx, y, &incy);
}
```

**📝 Save this as**: `c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\blas\level1\saxpy.c`

---

### Step 2: Create Test File

**File**: `tests/test_level1_saxpy.c`

```c
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

/* Forward declarations */
void saxpy_(const int* n, const float* alpha, const float* x, const int* incx,
            float* y, const int* incy);
void cblas_saxpy(const int n, const float alpha, const float* x, const int incx,
                 float* y, const int incy);
void daxpy_(const int* n, const double* alpha, const double* x, const int* incx,
            double* y, const int* incy);
void cblas_daxpy(const int n, const double alpha, const double* x, const int incx,
                 double* y, const int incy);

/* Helper macros for floating-point comparison */
#define ASSERT_FLOAT_NEAR(actual, expected, tol) \
    do { \
        float diff = fabsf((actual) - (expected)); \
        if (diff > tol) { \
            fprintf(stderr, "FAIL: Expected %.6f, got %.6f (diff=%.6e)\n", \
                    (expected), (actual), diff); \
            return 1; \
        } \
    } while(0)

#define ASSERT_DOUBLE_NEAR(actual, expected, tol) \
    do { \
        double diff = fabs((actual) - (expected)); \
        if (diff > tol) { \
            fprintf(stderr, "FAIL: Expected %.12f, got %.12f (diff=%.12e)\n", \
                    (expected), (actual), diff); \
            return 1; \
        } \
    } while(0)

/* ============================================================================
 * TEST 1: Basic Correctness (SAXPY - Float)
 * ============================================================================
 */
int test_saxpy_float_basic() {
    printf("Test 1: SAXPY Float - Basic Correctness... ");
    
    /* Test case: y := 2*x + y
     * x = [1, 2, 3]
     * y = [1, 2, 3]
     * Expected: y = [3, 6, 9]
     */
    int n = 3;
    float alpha = 2.0f;
    float x[] = {1.0f, 2.0f, 3.0f};
    float y[] = {1.0f, 2.0f, 3.0f};
    int incx = 1, incy = 1;
    
    saxpy_(&n, &alpha, x, &incx, y, &incy);
    
    ASSERT_FLOAT_NEAR(y[0], 3.0f, 1e-6f);
    ASSERT_FLOAT_NEAR(y[1], 6.0f, 1e-6f);
    ASSERT_FLOAT_NEAR(y[2], 9.0f, 1e-6f);
    
    printf("PASS\n");
    return 0;
}

/* ============================================================================
 * TEST 2: CBLAS Interface (Float)
 * ============================================================================
 */
int test_cblas_saxpy() {
    printf("Test 2: CBLAS SAXPY Float Interface... ");
    
    int n = 2;
    float alpha = 0.5f;
    float x[] = {4.0f, 8.0f};
    float y[] = {1.0f, 2.0f};
    int incx = 1, incy = 1;
    
    cblas_saxpy(n, alpha, x, incx, y, incy);
    
    ASSERT_FLOAT_NEAR(y[0], 3.0f, 1e-6f);  /* 0.5*4 + 1 = 3 */
    ASSERT_FLOAT_NEAR(y[1], 6.0f, 1e-6f);  /* 0.5*8 + 2 = 6 */
    
    printf("PASS\n");
    return 0;
}

/* ============================================================================
 * TEST 3: Stride Handling (Float)
 * ============================================================================
 */
int test_saxpy_stride() {
    printf("Test 3: SAXPY Float - Stride Handling... ");
    
    /* Test with stride=2 (process every other element)
     * x = [1, ?, 2, ?, 3, ?]  (incx=2: use indices 0, 2, 4)
     * y = [1, ?, 2, ?, 3, ?]  (incy=2: use indices 0, 2, 4)
     * n = 3 (process 3 elements)
     */
    int n = 3;
    float alpha = 1.0f;
    float x[] = {1.0f, 999.0f, 2.0f, 999.0f, 3.0f, 999.0f};  /* 999 = unused padding */
    float y[] = {1.0f, 999.0f, 2.0f, 999.0f, 3.0f, 999.0f};
    int incx = 2, incy = 2;
    
    saxpy_(&n, &alpha, x, &incx, y, &incy);
    
    ASSERT_FLOAT_NEAR(y[0], 2.0f, 1e-6f);   /* 1*1 + 1 = 2 */
    ASSERT_FLOAT_NEAR(y[2], 4.0f, 1e-6f);   /* 1*2 + 2 = 4 */
    ASSERT_FLOAT_NEAR(y[4], 6.0f, 1e-6f);   /* 1*3 + 3 = 6 */
    
    /* Verify unused elements unchanged */
    ASSERT_FLOAT_NEAR(y[1], 999.0f, 1e-6f);
    ASSERT_FLOAT_NEAR(y[3], 999.0f, 1e-6f);
    ASSERT_FLOAT_NEAR(y[5], 999.0f, 1e-6f);
    
    printf("PASS\n");
    return 0;
}

/* ============================================================================
 * TEST 4: Zero Alpha (Float)
 * ============================================================================
 */
int test_saxpy_zero_alpha() {
    printf("Test 4: SAXPY Float - Zero Alpha... ");
    
    /* When alpha=0, y should remain unchanged: y := 0*x + y = y */
    int n = 3;
    float alpha = 0.0f;
    float x[] = {100.0f, 200.0f, 300.0f};  /* Large values, should be ignored */
    float y[] = {1.0f, 2.0f, 3.0f};
    int incx = 1, incy = 1;
    
    saxpy_(&n, &alpha, x, &incx, y, &incy);
    
    ASSERT_FLOAT_NEAR(y[0], 1.0f, 1e-6f);
    ASSERT_FLOAT_NEAR(y[1], 2.0f, 1e-6f);
    ASSERT_FLOAT_NEAR(y[2], 3.0f, 1e-6f);
    
    printf("PASS\n");
    return 0;
}

/* ============================================================================
 * TEST 5: Double Precision (DAXPY)
 * ============================================================================
 */
int test_daxpy_double() {
    printf("Test 5: DAXPY Double - Basic Correctness... ");
    
    int n = 2;
    double alpha = 1.5;
    double x[] = {2.0, 3.0};
    double y[] = {1.0, 1.0};
    int incx = 1, incy = 1;
    
    daxpy_(&n, &alpha, x, &incx, y, &incy);
    
    ASSERT_DOUBLE_NEAR(y[0], 4.0, 1e-12);   /* 1.5*2 + 1 = 4 */
    ASSERT_DOUBLE_NEAR(y[1], 5.5, 1e-12);   /* 1.5*3 + 1 = 5.5 */
    
    printf("PASS\n");
    return 0;
}

/* ============================================================================
 * TEST 6: Large Vector (Float)
 * ============================================================================
 */
int test_saxpy_large_vector() {
    printf("Test 6: SAXPY Float - Large Vector (n=10000)... ");
    
    int n = 10000;
    float alpha = 1.0f;
    float* x = (float*)malloc(n * sizeof(float));
    float* y = (float*)malloc(n * sizeof(float));
    
    /* Initialize */
    for (int i = 0; i < n; i++) {
        x[i] = 1.0f + 0.001f * i;
        y[i] = 2.0f;
    }
    
    int incx = 1, incy = 1;
    saxpy_(&n, &alpha, x, &incx, y, &incy);
    
    /* Verify (spot checks) */
    ASSERT_FLOAT_NEAR(y[0], 3.0f, 1e-5f);
    ASSERT_FLOAT_NEAR(y[5000], 2.0f + 1.0f + 5.0f, 1e-5f);  /* 1 + 0.001*5000 + 2 */
    
    free(x);
    free(y);
    
    printf("PASS\n");
    return 0;
}

/* ============================================================================
 * MAIN TEST RUNNER
 * ============================================================================
 */
int main() {
    printf("\n=== SAXPY/DAXPY Unit Tests ===\n\n");
    
    int tests_run = 0;
    int tests_passed = 0;
    
    #define RUN_TEST(test_fn) \
        do { \
            tests_run++; \
            if (test_fn() == 0) { \
                tests_passed++; \
            } else { \
                fprintf(stderr, "Test FAILED\n"); \
            } \
        } while(0)
    
    RUN_TEST(test_saxpy_float_basic);
    RUN_TEST(test_cblas_saxpy);
    RUN_TEST(test_saxpy_stride);
    RUN_TEST(test_saxpy_zero_alpha);
    RUN_TEST(test_daxpy_double);
    RUN_TEST(test_saxpy_large_vector);
    
    printf("\n=== RESULTS ===\n");
    printf("Tests run: %d\n", tests_run);
    printf("Tests passed: %d\n", tests_passed);
    printf("Tests failed: %d\n", tests_run - tests_passed);
    
    if (tests_passed == tests_run) {
        printf("\n✅ ALL TESTS PASSED\n");
        return 0;
    } else {
        printf("\n❌ SOME TESTS FAILED\n");
        return 1;
    }
}
```

**📝 Save this as**: `c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\tests\test_level1_saxpy.c`

---

## 🔨 Build and Test

### Step 1: Configure CMake

```bash
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference
mkdir -p build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release -G "Unix Makefiles"
```

**Expected Output**:
```
-- Building BLAS/LAPACK Reference (6 operations)
--   BLAS Level 1: 1
--   BLAS Level 2: 0
--   BLAS Level 3: 0
--   LAPACK Drivers: 0
--   LAPACK Computational: 0
--   LAPACK Auxiliary: 0
```

### Step 2: Build Library

```bash
cmake --build . --config Release -j
```

**Expected**: Clean compilation with no errors

### Step 3: Create Test Executable

**File**: `tests/CMakeLists.txt` (create if doesn't exist)

```cmake
# Enable testing
enable_testing()

# Add test executable
add_executable(test_saxpy test_level1_saxpy.c)
target_link_libraries(test_saxpy PRIVATE blas_lapack_reference)
target_include_directories(test_saxpy PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../include)

# Register test
add_test(NAME saxpy COMMAND test_saxpy)
```

### Step 4: Update Main CMakeLists.txt

Add this near the end of main `CMakeLists.txt`:

```cmake
# Enable tests
enable_testing()
add_subdirectory(tests)
```

### Step 5: Build Tests

```bash
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build
cmake --build . --config Release
ctest --verbose
```

**Expected Output**:
```
Test project c:.../build
    Start  1: saxpy
1/1 Test #1: saxpy ............................. Passed

100% tests passed, 0 tests failed out of 1
```

---

## ✅ Validation Checklist

After implementation, verify:

- [ ] Code compiles without warnings (`-Wall -Wextra -Wpedantic`)
- [ ] All 6 unit tests pass
- [ ] SAXPY handles strides correctly (positive, negative, zero)
- [ ] DAXPY double-precision variant works
- [ ] CBLAS wrapper produces same results as Fortran interface
- [ ] Edge case: n=0 (no-op, doesn't crash)
- [ ] Edge case: alpha=0 (leaves y unchanged)
- [ ] Large vectors (n=10000) work correctly

---

## 🎯 Next Steps After SAXPY

1. **SCOPY** (Similar structure, even simpler)
   - `y[i] := x[i]`
   - Time: 30 minutes

2. **SSCAL** (In-place scaling)
   - `x[i] := alpha * x[i]`
   - Time: 30 minutes

3. **SDOT** (Return value, not in-place)
   - `result := sum(x[i] * y[i])`
   - Time: 45 minutes

4. **SNRM2** (Overflow handling challenge)
   - `result := sqrt(sum(x[i]^2))`
   - Time: 45 minutes

---

## 💡 Tips & Troubleshooting

### Common Mistakes

❌ **Forgetting underscore in Fortran names**
```c
/* WRONG */
void saxpy(...)  /* Missing underscore */

/* CORRECT */
void saxpy_(...)  /* Fortran convention */
```

❌ **Not handling stride properly**
```c
/* WRONG - assumes stride=1 */
for (int i = 0; i < n; i++) {
    y[i] = alpha * x[i] + y[i];  /* Bug! Ignores stride */
}

/* CORRECT - accounts for stride */
int ix = 0, iy = 0;
for (int i = 0; i < n; i++) {
    y[iy] = alpha * x[ix] + y[iy];
    ix += incx;
    iy += incy;
}
```

❌ **Passing parameters wrong to Fortran interface**
```c
/* WRONG */
float n = 3.0f;
saxpy_(n, 2.0f, x, 1, y, 1);  /* Passing by value */

/* CORRECT */
int n = 3;
float alpha = 2.0f;
int incx = 1, incy = 1;
saxpy_(&n, &alpha, x, &incx, y, &incy);  /* Pass-by-reference */
```

### If Build Fails

1. **CMake error**: Check CMake version ≥ 3.15
2. **Compiler error**: Ensure Clang is available: `clang --version`
3. **Linker error**: Check LLD is available: `lld-link --version`
4. **Missing headers**: Verify files in `include/blas_reference/` exist

---

## 📚 References

- [BLAS Level 1 Specification](https://www.netlib.org/blas/blast-forum/cblas-standards.pdf)
- [SAXPY Details](https://www.netlib.org/blas/blasqna.html#saxpy)
- [Stride Convention](https://en.wikipedia.org/wiki/Stride_of_an_array)

---

## 🚀 Ready to Code!

You now have:
- ✅ SAXPY implementation template
- ✅ Comprehensive test suite
- ✅ Build instructions
- ✅ Validation checklist

**Next**: Create the files and run the tests!

---

**Questions?** Refer back to this guide or check:
- `PHASE_0_DAY_3_PLAN.md` for overall plan
- `PHASE_0_DAY_3_IMPLEMENTATION_CHECKLIST.md` for task status
- `.github/copilot-instructions.md` for architecture details
