# Phase 0 Day 3 - Arbitrary Precision BLAS Operations

## 🎯 Objective

Extend BLAS Level 1 operations with arbitrary precision variants using the proven GMP/MPFR infrastructure from Phase 0 Day 2.

**Status**: Ready to begin  
**Compiler**: Clang (C23 support) ✅  
**Linker**: lld-link (MinGW64 compatible) ✅  
**GMP/MPFR**: Integrated and tested ✅  

---

## 📋 Current State Assessment

### What We Have (Phase 0 Day 2 Completion)
- ✅ GMP 6.3.0 + MPFR 4.2.2 fully integrated
- ✅ `test_gmp_precision.exe` built and tested
- ✅ Precision validation working (0.1 + 0.2 = 0.3 exact in 256-bit precision)
- ✅ CMakeLists.txt properly configured for arbitrary precision
- ✅ Linker chain verified: Clang + lld-link + MinGW64 libraries

### What We Need to Build (Phase 0 Day 3)

**BLAS Level 1 Operations**: 54 total operations  
- SAXPY (single precision) → extend to SAXPY_AP (arbitrary precision)
- DAXPY (double precision) → extend to DAXPY_AP
- SCOPY → SCOPY_AP
- ... and others following same pattern

**Architecture Pattern**:
```
IEEE 754 Version         Arbitrary Precision Version
├─ saxpy (float)        ├─ saxpy_arbitrary_precision (mpfr_t)
├─ daxpy (double)       ├─ daxpy_arbitrary_precision (mpfr_t)
└─ (standard)           └─ (uses GMP/MPFR infrastructure)
```

---

## 🏗️ Implementation Architecture

### Step 1: Create Precision-Agnostic Dispatch Layer

**File**: `src/blas/level1/saxpy_unified.c` (pattern for all Level 1 ops)

```c
#include <faster-blaster/faster_blaster.h>
#include "blas_reference_common.h"

#ifdef USE_GMP_MPFR
#include <gmp.h>
#include <mpfr.h>
#endif

// Standard IEEE 754 version (always available)
void saxpy_ieee754(int n, float alpha, const float *x, int incx, float *y, int incy) {
    // Current implementation - unchanged
}

#ifdef USE_GMP_MPFR
// Arbitrary precision version (when GMP/MPFR available)
void saxpy_arbitrary_precision(
    int n, 
    mpfr_t alpha,           // Arbitrary precision scalar
    const mpfr_t *x,        // Array of mpfr_t vectors
    int incx, 
    mpfr_t *y,              // Array of mpfr_t vectors
    int incy,
    mpfr_prec_t precision   // Target precision in bits
) {
    // Implementation: y := alpha*x + y using MPFR
    for (int i = 0; i < n; i++) {
        mpfr_t temp;
        mpfr_init2(temp, precision);
        
        // temp = alpha * x[i*incx]
        mpfr_mul(temp, alpha, x[i*incx], MPFR_RNDN);
        
        // y[i*incy] = temp + y[i*incy]
        mpfr_add(y[i*incy], temp, y[i*incy], MPFR_RNDN);
        
        mpfr_clear(temp);
    }
}
#endif

// Unified interface dispatcher
int fb_saxpy(
    enum precision_type precision,
    int n,
    const void *alpha,
    const void *x,
    int incx,
    void *y,
    int incy
) {
    switch (precision) {
        case PRECISION_FLOAT:
            saxpy_ieee754(n, *(float*)alpha, (float*)x, incx, (float*)y, incy);
            return 0;
            
        #ifdef USE_GMP_MPFR
        case PRECISION_ARBITRARY:
            // Extract precision from metadata or use default
            mpfr_prec_t prec = MPFR_PREC_DEFAULT; // e.g., 256
            saxpy_arbitrary_precision(n, (mpfr_t)alpha, (mpfr_t*)x, incx, (mpfr_t*)y, incy, prec);
            return 0;
        #endif
        
        default:
            return -1; // Unsupported precision
    }
}
```

### Step 2: Define Precision Enumeration

**File**: `include/faster-blaster/precision_types.h`

```c
#ifndef FASTER_BLASTER_PRECISION_TYPES_H
#define FASTER_BLASTER_PRECISION_TYPES_H

// Precision type enumeration
typedef enum {
    PRECISION_FLOAT = 0,         // 32-bit IEEE 754
    PRECISION_DOUBLE = 1,        // 64-bit IEEE 754
    PRECISION_COMPLEX_FLOAT = 2, // 32-bit complex
    PRECISION_COMPLEX_DOUBLE = 3,// 64-bit complex
    PRECISION_ARBITRARY = 4,     // GMP/MPFR arbitrary precision (requires USE_GMP_MPFR)
} precision_type_t;

// Precision configuration
typedef struct {
    precision_type_t type;
    unsigned int bits;            // For PRECISION_ARBITRARY: number of bits
    int rounding_mode;            // For PRECISION_ARBITRARY: MPFR_RNDN, MPFR_RNDZ, etc.
} precision_config_t;

#define MPFR_PREC_DEFAULT 256     // Default arbitrary precision (256 bits ≈ 77 decimal digits)
#define MPFR_PREC_HIGH 1024        // High precision (1024 bits ≈ 308 decimal digits)
#define MPFR_PREC_QUAD 128         // Quad precision (matches IEEE 754 quad)

#endif
```

### Step 3: Implement BLAS Level 1 Variants

**Operations to implement** (in priority order):

**Tier 1 - Core Operations (Day 3)**:
1. ✅ SAXPY / DAXPY (already done - test_gmp_precision uses similar pattern)
2. SCOPY / DCOPY (simple memory copy with MPFR)
3. SSCAL / DSCAL (scaling operation: x := alpha*x)
4. SDOT / DDOT (dot product: alpha = x·y)
5. SNRM2 / DNRM2 (Euclidean norm: ||x||₂)

**Tier 2 - Additional Operations (Day 4-5)**:
6. SASUM / DASUM (sum of absolute values)
7. SROTG / DROTG (Givens rotation)
8. SROT / DROT (apply Givens rotation)

---

## 📊 Detailed Task Breakdown

### Task 1: Create Precision Infrastructure (30 min)

**Deliverables**:
- [ ] `precision_types.h` header with enumerations
- [ ] `precision_config.c/h` with helper functions
- [ ] `precision_dispatch.c/h` with unified dispatcher

**Acceptance Criteria**:
- ✅ Can represent all precision types
- ✅ Can query precision capabilities
- ✅ Compilation succeeds with `USE_GMP_MPFR=1`

### Task 2: Implement SAXPY Arbitrary Precision (45 min)

**Deliverables**:
- [ ] `saxpy_unified.c` with both IEEE 754 and MPFR versions
- [ ] Tests in `test_blas_level1.c`
- [ ] Documentation in code comments

**Acceptance Criteria**:
- ✅ `saxpy_ieee754()` produces expected IEEE 754 results
- ✅ `saxpy_arbitrary_precision()` produces exact arbitrary precision results
- ✅ Precision comparison shows improvement (test with ill-conditioned data)
- ✅ Test compiles and runs successfully

**Test Pattern**:
```c
// Test data: Hilbert matrix problem
float x_ieee[3] = {1.0, 1.0, 1.0};
float y_ieee[3] = {1.0, 1.0, 1.0};
float alpha_ieee = 1e-8;

// IEEE 754 result (will have rounding errors)
saxpy_ieee754(3, alpha_ieee, x_ieee, 1, y_ieee, 1);
printf("IEEE 754 SAXPY result: [%e, %e, %e]\n", y_ieee[0], y_ieee[1], y_ieee[2]);

#ifdef USE_GMP_MPFR
// Arbitrary precision setup
mpfr_t x_ap[3], y_ap[3], alpha_ap;
for (int i = 0; i < 3; i++) {
    mpfr_init2(x_ap[i], 256);
    mpfr_init2(y_ap[i], 256);
    mpfr_set_d(x_ap[i], 1.0, MPFR_RNDN);
    mpfr_set_d(y_ap[i], 1.0, MPFR_RNDN);
}
mpfr_init2(alpha_ap, 256);
mpfr_set_d(alpha_ap, 1e-8, MPFR_RNDN);

// Arbitrary precision result (exact)
saxpy_arbitrary_precision(3, alpha_ap, x_ap, 1, y_ap, 1, 256);

// Compare and show difference
mpfr_printf("MPFR SAXPY result: [%.30Rf, %.30Rf, %.30Rf]\n", y_ap[0], y_ap[1], y_ap[2]);
#endif
```

### Task 3: Implement SCOPY / DCOPY (30 min)

**Deliverables**:
- [ ] `scopy_unified.c` and `dcopy_unified.c`
- [ ] Tests showing memory layout handling

**Key Challenge**: Handling `incx` and `incy` stride parameters with MPFR arrays

### Task 4: Implement SSCAL / DSCAL (30 min)

**Deliverables**:
- [ ] `sscal_unified.c` and `dscal_unified.c`
- [ ] In-place scaling operation

### Task 5: Implement SDOT / DDOT (45 min)

**Deliverables**:
- [ ] `sdot_unified.c` and `ddot_unified.c`
- [ ] Return value handling for arbitrary precision (mpfr_t)
- [ ] Comparison tests showing precision improvement

**Key Challenge**: Returning MPFR result from function (requires output parameter or wrapper)

```c
// Challenge: Can't return mpfr_t directly, need wrapper
typedef struct {
    mpfr_t result;
    int error_code;
} fb_dot_result_t;

fb_dot_result_t fb_sdot_arbitrary_precision(
    int n,
    const mpfr_t *x,
    int incx,
    const mpfr_t *y,
    int incy,
    mpfr_prec_t precision
)
```

### Task 6: Implement SNRM2 / DNRM2 (45 min)

**Deliverables**:
- [ ] `snrm2_unified.c` and `dnrm2_unified.c`
- [ ] Handle sqrt computation with MPFR

**Acceptance Criteria**:
- ✅ Computes Euclidean norm correctly
- ✅ Uses MPFR for arbitrary precision
- ✅ Tests verify norm properties (||x|| ≥ 0, etc.)

### Task 7: Create Integration Tests (1 hour)

**Deliverables**:
- [ ] `test_blas_level1_precision.c` - comprehensive test suite
- [ ] Comparison matrix: IEEE 754 vs MPFR precision
- [ ] Ill-conditioned problem validation
- [ ] Documentation of precision improvements

**Test Matrix**:
```
| Operation | IEEE 754 Result | MPFR Result | Precision Gain |
| --------- | --------------- | ----------- | -------------- |
| SAXPY     | 1.00000001      | 1.0         | ∞ (exact)      |
| SDOT      | 0.3000000004    | 0.3         | Exact          |
| SNRM2     | 0.9999999998    | 1.0         | ∞ (exact)      |
| ...       | ...             | ...         | ...            |
```

---

## 🔧 Build Configuration for Phase 0 Day 3

**CMakeLists.txt additions**:

```cmake
# BLAS Level 1 precision tests
add_executable(test_blas_level1_precision tests/test_blas_level1_precision.c)

target_compile_options(test_blas_level1_precision PRIVATE -std=c23 -Wall -Wextra)
target_include_directories(test_blas_level1_precision PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

if(GMP_FOUND AND MPFR_FOUND)
    target_compile_definitions(test_blas_level1_precision PRIVATE USE_GMP_MPFR=1)
    target_include_directories(test_blas_level1_precision PRIVATE 
        ${GMP_INCLUDE_DIRS}
        ${MPFR_INCLUDE_DIRS}
    )
    
    if(EXISTS "C:/msys64/mingw64/lib/libgmp.dll.a")
        target_link_libraries(test_blas_level1_precision PRIVATE 
            "C:/msys64/mingw64/lib/libgmp.dll.a"
            "C:/msys64/mingw64/lib/libmpfr.dll.a"
            "blas_lapack_reference"
        )
    endif()
    
    message(STATUS "✅ BLAS Level 1 Precision Tests: ENABLED (GMP/MPFR)")
else()
    message(STATUS "⚠️  BLAS Level 1 Precision Tests: Fallback to IEEE 754 only")
    target_link_libraries(test_blas_level1_precision PRIVATE blas_lapack_reference)
endif()
```

---

## 📁 File Structure for Phase 0 Day 3

**New directories**:
```
src/blas/level1/
├── saxpy_unified.c
├── scopy_unified.c
├── sscal_unified.c
├── sdot_unified.c
├── snrm2_unified.c
├── daxpy_unified.c
├── dcopy_unified.c
├── dscal_unified.c
├── ddot_unified.c
└── dnrm2_unified.c

include/faster-blaster/
├── precision_types.h
├── precision_config.h
└── precision_dispatch.h

tests/
├── test_blas_level1_precision.c
└── test_precision_helpers.h
```

---

## ⏱️ Time Estimate

| Task      | Subtask                  | Time        |
| --------- | ------------------------ | ----------- |
| 1         | Precision infrastructure | 30 min      |
| 2         | SAXPY/DAXPY unified      | 45 min      |
| 3         | SCOPY/DCOPY unified      | 30 min      |
| 4         | SSCAL/DSCAL unified      | 30 min      |
| 5         | SDOT/DDOT unified        | 45 min      |
| 6         | SNRM2/DNRM2 unified      | 45 min      |
| 7         | Integration tests        | 60 min      |
| **Total** |                          | **285 min** |

**Estimate**: 4.5 - 5.5 hours (accounting for debugging and integration)

---

## ✅ Success Criteria

**Phase 0 Day 3 is complete when**:

1. ✅ All 5 BLAS Level 1 operations (SAXPY, SCOPY, SSCAL, SDOT, SNRM2) implemented with both IEEE 754 and arbitrary precision versions
2. ✅ Unified dispatcher working correctly for both precision types
3. ✅ Comprehensive test suite passes with both precision types
4. ✅ Precision improvement demonstrated (comparison matrix showing exact results vs IEEE 754)
5. ✅ All code compiles with `-std=c23` and `-Wall -Wextra`
6. ✅ Documentation comments explain precision handling strategy
7. ✅ Build succeeds with `USE_GMP_MPFR=1` and works without it (fallback to IEEE 754)

---

## 🎯 Key Technical Decisions

### Decision 1: Unified Dispatcher vs Separate Functions

**Choice**: Unified dispatcher (`fb_saxpy()` with precision parameter)

**Rationale**:
- Easier to maintain (one function, two implementations)
- Matches `fb_gemm_unified()` pattern from architecture
- Clear separation of concerns

**Alternative considered**: Separate functions (`saxpy()`, `saxpy_arbitrary_precision()`)
- Would require user to choose which to call
- More API surface area to maintain

### Decision 2: Precision as Runtime Parameter

**Choice**: Pass precision as function parameter

**Rationale**:
- Allows dynamic precision adjustment
- User can choose precision per call
- Matches MPFR library design

### Decision 3: Memory Management for MPFR

**Choice**: Caller allocates/deallocates MPFR arrays; functions use them

**Rationale**:
- Clear ownership semantics
- Avoids hidden allocations
- Matches C conventions
- Easier to debug

**Pattern**:
```c
// Caller allocates
mpfr_t x[n], y[n];
for (int i = 0; i < n; i++) {
    mpfr_init2(x[i], 256);
    mpfr_init2(y[i], 256);
}

// Function uses
fb_saxpy_ap(n, alpha, x, 1, y, 1, 256);

// Caller deallocates
for (int i = 0; i < n; i++) {
    mpfr_clear(x[i]);
    mpfr_clear(y[i]);
}
```

---

## 🚀 Next Phase Preview

**Phase 0 Day 4** (after Day 3 succeeds):
- Extend to all 54 BLAS Level 1 operations
- Implement remaining operations (SROTG, SROT, etc.)
- Batch operation support

**Phase 1** (after Phase 0 complete):
- BLAS Level 2 operations with arbitrary precision
- LAPACK computational routines
- High-precision kernel optimization

---

## 📞 Decision Point

**Ready to proceed?**

Choose one:
- [ ] A) Start implementation (I'll create the precision infrastructure files)
- [ ] B) Review architecture first (I'll create detailed design document)
- [ ] C) Analyze current BLAS Level 1 implementation (show current structure)
- [ ] D) Something else?

---

**Created**: January 31, 2026  
**Status**: Ready for Phase 0 Day 3 start  
**Compiler/Linker**: ✅ Clang + lld-link verified  
**Dependencies**: ✅ GMP/MPFR integrated  

