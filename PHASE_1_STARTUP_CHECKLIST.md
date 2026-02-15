# Phase 1 Startup Checklist - BLAS Level 1 Implementation

## ✅ Phase 0 Status: COMPLETE

All infrastructure in place:
- ✅ 8 new headers created (quad-precision, compensated, IEEE 754, config, master, LAPACK sections)
- ✅ Build configuration system operational (30+ feature flags)
- ✅ Precision tiers stacked (Tier 1: quad, Tier 2: compensated, Tier 3: extended, Tier 4: standard)
- ✅ Complete architectural documentation (1,200+ lines)

**Next Immediate Step**: File restoration (219 corrupted BLAS/LAPACK files)

---

## Phase 1 Scope: BLAS Level 1 (56 operations × 4 precisions = 224 functions)

### Operations to Implement (56 base operations):

**Rotation Operations (14 ops)**
- SROTG/DROTG/CROTG/ZROTG - Generate Givens rotation
- SROTMG/DROTMG - Generate modified Givens
- SROT/DROT/CROT/ZROT - Apply Givens rotation
- CSROT/ZDROT - Apply rotation (real params, complex vectors)
- SROTM/DROTM - Apply modified Givens

**Vector Operations (32 ops)**
- SSWAP/DSWAP/CSWAP/ZSWAP - Vector swap
- SSCAL/DSCAL/CSCAL/ZSCAL - Vector scaling
- CSSCAL/ZDSCAL - Scale complex by real
- SCOPY/DCOPY/CCOPY/ZCOPY - Vector copy
- SAXPY/DAXPY/CAXPY/ZAXPY - Y := α*X + Y (**KEY OPERATION**)
- SDOT/DDOT - Dot product (real) (**NEEDS COMPENSATION**)
- CDOTU/ZDOTU - Dot product (complex, unconjugated)
- CDOTC/ZDOTC - Dot product (complex, conjugated)
- SNRM2/DNRM2/SCNRM2/ZNRM2 - Euclidean norm (**NEEDS COMPENSATION**)
- SASUM/DASUM/SCASUM/DZASUM - Sum of absolute values
- ISAMAX/IDAMAX/ICAMAX/IZAMAX - Index of max absolute value

**Implementation Priority**:
1. **Phase 1.1 (Week 1)**: SAXPY, SCOPY, SSCAL (simplest)
2. **Phase 1.2 (Week 2)**: DOT, NRM2, ASUM (require compensation)
3. **Phase 1.3 (Week 3)**: Rotation ops, remaining operations
4. **Phase 1.4 (Week 4)**: Testing, optimization, validation

---

## Implementation Strategy

### Step 1: Choose Single Operation to Start
Recommendation: **SAXPY** (Single-precision Y := α*X + Y)
- Simplest logic: `y[i] = alpha * x[i] + y[i]`
- Foundation for understanding Fortran conventions
- Good template for remaining 223 functions
- Easy to test

### Step 2: Create Implementation Template

File: `src/blas/l1/saxpy.c`
```c
#include "../../include/faster_blaster_reference.h"

/**
 * SAXPY - Single-precision vector sum
 * y := alpha * x + y
 * 
 * @param n     Vector length
 * @param alpha Scalar multiplier
 * @param x     Input vector (length n, stride incx)
 * @param incx  Stride for x (usually 1)
 * @param y     Input/output vector (length n, stride incy)
 * @param incy  Stride for y (usually 1)
 * 
 * Fortran77 compatibility: saxpy_(&n, &alpha, x, &incx, y, &incy);
 */
void saxpy_(const int* n_ptr, const float* alpha_ptr,
           const float* x, const int* incx_ptr,
           float* y, const int* incy_ptr)
{
    const int n = *n_ptr;
    const float alpha = *alpha_ptr;
    const int incx = *incx_ptr;
    const int incy = *incy_ptr;
    
    if (n <= 0 || alpha == 0.0f) return;  // Early exit
    
    if (incx == 1 && incy == 1) {
        // Contiguous case: standard loop
        for (int i = 0; i < n; i++) {
            y[i] = alpha * x[i] + y[i];
        }
    } else {
        // Strided case: indirect access
        for (int i = 0, ix = 0, iy = 0; i < n; i++, ix += incx, iy += incy) {
            y[iy] = alpha * x[ix] + y[iy];
        }
    }
}

// C11 wrapper for user convenience
void saxpy(int n, float alpha, const float* x, int incx, float* y, int incy) {
    saxpy_(&n, &alpha, x, &incx, y, &incy);
}
```

### Step 3: Add Precision Variants
Same file, add for double:
```c
void daxpy_(const int* n_ptr, const double* alpha_ptr,
           const double* x, const int* incx_ptr,
           double* y, const int* incy_ptr)
{
    const int n = *n_ptr;
    const double alpha = *alpha_ptr;
    const int incx = *incx_ptr;
    const int incy = *incy_ptr;
    
    if (n <= 0 || alpha == 0.0) return;
    
    if (incx == 1 && incy == 1) {
        for (int i = 0; i < n; i++) {
            y[i] = alpha * x[i] + y[i];
        }
    } else {
        for (int i = 0, ix = 0, iy = 0; i < n; i++, ix += incx, iy += incy) {
            y[iy] = alpha * x[ix] + y[iy];
        }
    }
}
```

### Step 4: Add Complex Support
For CAXPY (complex single-precision):
```c
void caxpy_(const int* n_ptr, const float _Complex* alpha_ptr,
           const float _Complex* x, const int* incx_ptr,
           float _Complex* y, const int* incy_ptr)
{
    const int n = *n_ptr;
    const float _Complex alpha = *alpha_ptr;
    const int incx = *incx_ptr;
    const int incy = *incy_ptr;
    
    if (n <= 0 || (crealf(alpha) == 0.0f && cimagf(alpha) == 0.0f)) return;
    
    if (incx == 1 && incy == 1) {
        for (int i = 0; i < n; i++) {
            y[i] = alpha * x[i] + y[i];
        }
    } else {
        for (int i = 0, ix = 0, iy = 0; i < n; i++, ix += incx, iy += incy) {
            y[iy] = alpha * x[ix] + y[iy];
        }
    }
}
```

### Step 5: Create Corresponding Header Entry
File: `include/blas_l1_reference.h`
```c
// Vector sum: y := alpha * x + y
void saxpy_(const int* n, const float* alpha, const float* x, const int* incx,
           float* y, const int* incy);
void saxpy(int n, float alpha, const float* x, int incx, float* y, int incy);

void daxpy_(const int* n, const double* alpha, const double* x, const int* incx,
           double* y, const int* incy);
void daxpy(int n, double alpha, const double* x, int incx, double* y, int incy);

void caxpy_(const int* n, const float _Complex* alpha, const float _Complex* x, const int* incx,
           float _Complex* y, const int* incy);
void caxpy(int n, float _Complex alpha, const float _Complex* x, int incx, float _Complex* y, int incy);

void zaxpy_(const int* n, const double _Complex* alpha, const double _Complex* x, const int* incx,
           double _Complex* y, const int* incy);
void zaxpy(int n, double _Complex alpha, const double _Complex* x, int incx, double _Complex* y, int incy);
```

---

## Phase 1 Testing Approach

### Test Categories (per operation):

1. **Correctness Tests** (5-10 per operation)
   - Normal vectors (n=10, 100, 1000)
   - Unit stride (incx=1, incy=1)
   - Non-unit stride (incx=2, incy=3)
   - Overlapping arrays
   - Scalar=0 or vector=0 (edge cases)

2. **Special Value Tests** (8 per operation × 4 precisions = 32)
   - NaN input → NaN output
   - Inf input → Inf output
   - Denormal input (tiny numbers)
   - Signed zero handling
   - Large exponent differences

3. **IEEE 754 Compliance Tests** (4 per operation)
   - Verify rounding behavior
   - Check overflow/underflow handling
   - Validate sign preservation

### Unit Test Template: `test/test_blas_l1_saxpy.c`
```c
#include <stdio.h>
#include <math.h>
#include <string.h>
#include "faster_blaster_reference.h"

void test_saxpy_basic() {
    // Simple case: y = [1,2,3], alpha=2, x=[1,1,1]
    // Expected: y = [3,4,5]
    float x[] = {1.0f, 1.0f, 1.0f};
    float y[] = {1.0f, 2.0f, 3.0f};
    float alpha = 2.0f;
    
    saxpy_(3, &alpha, x, 1, y, 1);
    
    assert(y[0] == 3.0f);
    assert(y[1] == 4.0f);
    assert(y[2] == 5.0f);
    printf("✓ test_saxpy_basic passed\n");
}

void test_saxpy_strided() {
    // Strided case: x=[1,99,2,99,3], y=[1,99,2,99,3] with stride=2
    // Should process indices [0,2,4] only
    float x[] = {1.0f, 99.0f, 2.0f, 99.0f, 3.0f};
    float y[] = {1.0f, 99.0f, 2.0f, 99.0f, 3.0f};
    float alpha = 2.0f;
    
    saxpy_(3, &alpha, x, 2, y, 2);
    
    assert(y[0] == 3.0f);   // 1 + 2*1
    assert(y[1] == 99.0f);  // Unchanged (skipped)
    assert(y[2] == 6.0f);   // 2 + 2*2
    assert(y[3] == 99.0f);  // Unchanged
    assert(y[4] == 9.0f);   // 3 + 2*3
    printf("✓ test_saxpy_strided passed\n");
}

void test_saxpy_nan_handling() {
    float x[] = {1.0f};
    float y[] = {NAN};
    float alpha = 1.0f;
    
    saxpy_(1, &alpha, x, 1, y, 1);
    
    assert(isnan(y[0]));  // NaN propagates
    printf("✓ test_saxpy_nan_handling passed\n");
}

int main() {
    test_saxpy_basic();
    test_saxpy_strided();
    test_saxpy_nan_handling();
    printf("\n✓ All SAXPY tests passed\n");
    return 0;
}
```

---

## Phase 1 Compilation & Verification

### Step 1: Compile First Operation
```bash
gcc -std=c23 -Wall -O2 -fno-fast-math -fquadmath \
    -I./include \
    -c src/blas/l1/saxpy.c -o build/saxpy.o
```

### Step 2: Compile & Run Tests
```bash
gcc -std=c23 -Wall -O2 -fno-fast-math -fquadmath \
    -I./include \
    -c test/test_blas_l1_saxpy.c -o build/test_saxpy.o

gcc -o build/test_saxpy build/saxpy.o build/test_saxpy.o -lm

./build/test_saxpy
```

### Step 3: Verify Against Reference (if available)
```bash
# Compare output with Netlib BLAS for numerical accuracy
# or run against CBLAS reference if available
```

---

## Key Learnings for Phase 1 Operations

### Fortran Calling Convention
- Parameters passed by reference (pointers to scalars)
- Function names end with underscore: `saxpy_`
- C wrapper provided for user convenience: `saxpy` (no underscore)

### Precision Handling
- Single (S/C): `float` / `float _Complex`
- Double (D/Z): `double` / `double _Complex`
- Use same logic, just different types
- Total: 56 operations × 4 precisions = 224 functions

### Edge Cases
- `n <= 0`: Return immediately
- `alpha == 0`: Can optimize (but must still update y)
- `incx == 0` or `incy == 0`: Mathematically undefined (usually error)
- Strides can be negative (reverse iteration)

### Compensation Strategies
**For operations like DOT, NRM2, ASUM** (Phase 1.2):
- Use Kahan summation if `USE_KAHAN_SUMMATION`
- Use FMA-based if `USE_FMA` available
- Fall back to standard if neither
- See `blas_compensated.h` for templates

### Verification Strategy
1. Test each operation with 3 sizes (small, medium, large)
2. Test each stride combination (1,1), (2,2), (1,2), (2,1)
3. Test special values (NaN, Inf, denormals, zero)
4. Cross-check complex operations with manual calculation
5. Verify IEEE 754 compliance with edge case tests

---

## Timeline for Phase 1

| Week  | Task                                     | Operations | Target                           |
| ----- | ---------------------------------------- | ---------- | -------------------------------- |
| **1** | Simple ops (copy, scale, swap, axpy)     | 16         | 64 functions (4 precisions each) |
| **2** | Dot products & norms (with compensation) | 10         | 40 functions                     |
| **3** | Rotation operations                      | 14         | 56 functions                     |
| **4** | Testing, optimization, validation        | All 56     | 224 functions complete ✓         |

After Phase 1: Move to BLAS L2 (matrix-vector operations)

---

## Files to Create/Modify

### New Files (Phase 1)
```
src/blas/l1/
├── saxpy.c          (224 lines: 4 precisions)
├── scopy.c
├── sscal.c
├── sswap.c
├── sdot.c           (with Kahan compensation)
├── snrm2.c          (with Kahan compensation)
├── sasum.c
├── isamax.c
├── srotg.c
├── srot.c
└── ... (remaining 46 base operations × 4)

test/
├── test_blas_l1_saxpy.c
├── test_blas_l1_sdot.c
├── test_blas_l1_snrm2.c
└── ... (comprehensive test suite)
```

### Modified Files (Phase 1)
```
include/
├── blas_l1_reference.h  (add all 224 function declarations)

CMakeLists.txt (add src/blas/l1/*.c compilation rules)
```

---

## Ready for Phase 1!

✅ All Phase 0 infrastructure complete  
✅ Build system configured  
✅ Precision tiers stacked  
✅ IEEE 754 compliance established  

**Next Step**: Begin Phase 1.1 with SAXPY operation  
**Estimated Duration**: 4 weeks to complete all 224 functions  
**Quality Gates**: Unit tests, IEEE 754 verification, special value handling
