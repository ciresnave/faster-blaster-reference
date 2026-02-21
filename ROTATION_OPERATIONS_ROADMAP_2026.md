# ROTATION OPERATIONS IMPLEMENTATION ROADMAP
## BLAS Level 1 Rotation Family - Logical Dependency Order

**Date**: January 28, 2026  
**Status**: Phase 1 - Establish Foundational Rotation Operations  
**Total Operations**: 14 remaining (SROTG, DROTG complete)  
**Estimated Duration**: 2-3 operations per session (unlimited time)

---

## PART 1: DEPENDENCY HIERARCHY

### Operation Family Structure

```
ROTATION OPERATIONS (14 total, 2 complete, 12 remaining)
│
├── TIER 1: CORE GENERATORS (COMPLETE ✅)
│   ├── SROTG (single precision)  ✅ 
│   └── DROTG (double precision)  ✅
│
├── TIER 2: BASIC APPLY ROTATIONS (NEXT ⏭️)
│   ├── SROT  - single precision apply rotation
│   ├── DROT  - double precision apply rotation (COMPLETE ✅)
│   ├── CROT  - complex single apply rotation
│   └── ZROT  - complex double apply rotation
│
├── TIER 3: COMPLEX GENERATORS (DEPENDS ON TIER 2)
│   ├── CROTG - complex single generator
│   └── ZROTG - complex double generator
│
├── TIER 4: COMPLEX VARIANTS (DEPENDS ON TIER 3)
│   ├── CSROT - complex single with real rotation
│   └── ZDROT - complex double with real rotation
│
└── TIER 5: MODIFIED GIVENS (INDEPENDENT)
    ├── SROTMG - single modified generator
    ├── DROTMG - double modified generator
    ├── SROTM  - single modified apply
    └── DROTM  - double modified apply
```

### Why This Order?

1. **Tier 1 (Generators)** must exist before Tier 2 (Apply operations use generator logic)
2. **Tier 2 (Basic Apply)** must precede Tier 3 (Complex generators reference Tier 2 patterns)
3. **Tier 3 (Complex Generators)** required by Tier 4 (Complex variants use complex generators)
4. **Tier 5 (Modified Givens)** independent (can be done in any order, placed last for clarity)

---

## PART 2: CURRENT STATE SUMMARY

### Completed (✅)

| Operation | File    | Status     | Lines | Algorithm                                 |
| --------- | ------- | ---------- | ----- | ----------------------------------------- |
| **SROTG** | srotg.c | ✅ Complete | 103   | 3-entry pattern (ref + Fortran77 + CBLAS) |
| **DROTG** | drotg.c | ✅ Complete | 103   | 3-entry pattern (ref + Fortran77 + CBLAS) |
| **DROT**  | drot.c  | ✅ Complete | ~100  | Contiguous + general stride paths         |

### Remaining (⏭️)

**Tier 2 Priority** (3 operations - START HERE):
| Operation | File   | Status | Depends On | Template                            |
| --------- | ------ | ------ | ---------- | ----------------------------------- |
| **SROT**  | srot.c | ⏭️ Next | DROT       | DROT.c (reduce to single precision) |
| **CROT**  | crot.c | ⏭️ Next | DROT       | DROT.c + complex handling           |
| **ZROT**  | zrot.c | ⏭️ Next | DROT       | DROT.c (keep as double complex)     |

**Tier 3** (2 operations - AFTER TIER 2):
| Operation | File    | Status   | Depends On      | Template                   |
| --------- | ------- | -------- | --------------- | -------------------------- |
| **CROTG** | crotg.c | ⏳ Queued | SROTG + complex | SROTG.c + complex handling |
| **ZROTG** | zrotg.c | ⏳ Queued | DROTG + complex | DROTG.c + complex handling |

**Tier 4** (2 operations - AFTER TIER 3):
| Operation | File    | Status   | Depends On | Template                     |
| --------- | ------- | -------- | ---------- | ---------------------------- |
| **CSROT** | csrot.c | ⏳ Queued | CROTG      | CROT.c + real rotation logic |
| **ZDROT** | zdrot.c | ⏳ Queued | ZROTG      | ZROT.c + real rotation logic |

**Tier 5** (4 operations - INDEPENDENT, LAST):
| Operation  | File     | Status   | Depends On | Notes                          |
| ---------- | -------- | -------- | ---------- | ------------------------------ |
| **SROTMG** | srotmg.c | ⏳ Queued | None       | Modified Givens generator      |
| **DROTMG** | drotmg.c | ⏳ Queued | None       | Modified Givens generator      |
| **SROTM**  | srotm.c  | ⏳ Queued | SROTMG     | Modified Givens apply (single) |
| **DROTM**  | drotm.c  | ⏳ Queued | DROTMG     | Modified Givens apply (double) |

---

## PART 3: TIER 2 IMPLEMENTATION GUIDE

### SROT (Single Precision Apply Rotation)

**What it does**: Apply a Givens rotation to two single-precision vectors x and y

```c
// x_new = c*x + s*y
// y_new = c*y - s*x
```

**Template source**: DROT.c (exactly replicate, change `double` to `float`)

**Signatures**:
```c
// Fortran77 interface (all by reference)
void srot_(const int *n, float *x, const int *incx,
          float *y, const int *incy, const float *c, const float *s);

// CBLAS interface (scalars by value)
void cblas_srot(const int n, float *x, const int incx,
               float *y, const int incy, const float c, const float s);

// Reference implementation
void srot_ref(const int n, float *x, const int incx,
             float *y, const int incy, const float c, const float s);
```

**Key points**:
- Identical structure to DROT, just single precision
- Same contiguous + general stride optimization pattern
- No special compensation needed (Tier 1 operation)

**Expected file size**: ~100 lines

---

### CROT (Complex Single Apply Rotation)

**What it does**: Apply complex rotation to complex single-precision vectors

```c
// x_new = c*x + s*y
// y_new = c*y - conj(s)*x
```

**Template source**: DROT.c + complex number handling

**Signatures**:
```c
// Fortran77 interface
void crot_(const int *n, float _Complex *x, const int *incx,
          float _Complex *y, const int *incy,
          const float *c, const float _Complex *s);

// CBLAS interface
void cblas_crot(const int n, float _Complex *x, const int incx,
               float _Complex *y, const int incy,
               const float c, const float _Complex s);

// Reference implementation
void crot_ref(const int n, float _Complex *x, const int incx,
             float _Complex *y, const int incy,
             const float c, const float _Complex s);
```

**Key differences from DROT**:
- Use `float _Complex` instead of `float`
- Conjugate in second formula: `conj(s)*x` instead of `s*x`
- Complex multiplication: `(a + bi) * (c + di) = (ac - bd) + (ad + bc)i`

**Complex multiplication macros**:
```c
#include <complex.h>

// C99/C11/C23 built-in
float _Complex z = x * y;  // Automatic complex multiply

// Or explicit if needed
float _Complex cmul(float _Complex a, float _Complex b) {
    return (crealf(a) * crealf(b) - cimagf(a) * cimagf(b)) +
           (crealf(a) * cimagf(b) + cimagf(a) * crealf(b)) * I;
}
```

**Expected file size**: ~110 lines

---

### ZROT (Complex Double Apply Rotation)

**What it does**: Apply complex rotation to complex double-precision vectors

```c
// x_new = c*x + s*y
// y_new = c*y - conj(s)*x
```

**Template source**: DROT.c + complex double handling

**Signatures**:
```c
// Fortran77 interface
void zrot_(const int *n, double _Complex *x, const int *incx,
          double _Complex *y, const int *incy,
          const double *c, const double _Complex *s);

// CBLAS interface
void cblas_zrot(const int n, double _Complex *x, const int incx,
               double _Complex *y, const int incy,
               const double c, const double _Complex s);

// Reference implementation
void zrot_ref(const int n, double _Complex *x, const int incx,
             double _Complex *y, const int incy,
             const double c, const double _Complex s);
```

**Key differences from CROT**:
- Use `double _Complex` instead of `float _Complex`
- Use `creal()` / `cimag()` instead of `crealf()` / `cimagf()`
- Use `conj()` instead of `conjf()`

**Expected file size**: ~110 lines

---

## PART 4: TIER 3 IMPLEMENTATION GUIDE

### CROTG (Complex Single Givens Generator)

**What it does**: Generate rotation parameters for complex single-precision numbers

```
Given complex a and b, compute c (real) and s (complex) such that:
  [ c   conj(s) ] [ a ]   [ r ]
  [-s       c   ] [ b ] = [ 0 ]
```

**Template source**: SROTG.c + complex handling

**Signatures**:
```c
void crotg_(float _Complex *a, const float _Complex *b,
           float *c, float _Complex *s);

void cblas_crotg(float _Complex *a, const float _Complex b,
                float *c, float _Complex *s);

void crotg_ref(float _Complex *a, const float _Complex b,
              float *c, float _Complex *s);
```

**Algorithm differences from SROTG**:
- Compute magnitude of complex numbers: `|z| = sqrt(real²+ imag²)`
- c is real (scalar), s is complex
- Need to handle complex conjugate in rotation

**C23 complex functions**:
```c
#include <complex.h>

float complex_mag(float _Complex z) {
    return cabsf(z);  // |z| = sqrt(real² + imag²)
}

float _Complex z_conj = conjf(z);  // Conjugate

// Phase angle
float phase = cargf(z);  // atan2(imag, real)
```

**Expected file size**: ~120 lines

---

### ZROTG (Complex Double Givens Generator)

**What it does**: Double-precision equivalent of CROTG

**Template source**: DROTG.c + complex handling

**Signatures**:
```c
void zrotg_(double _Complex *a, const double _Complex *b,
           double *c, double _Complex *s);

void cblas_zrotg(double _Complex *a, const double _Complex b,
                double *c, double _Complex *s);

void zrotg_ref(double _Complex *a, const double _Complex b,
              double *c, double _Complex *s);
```

**Key differences from CROTG**:
- Use `double _Complex` instead of `float _Complex`
- Use `cabs()` instead of `cabsf()`
- Use `carg()` instead of `cargf()`
- Use `conj()` instead of `conjf()`

**Expected file size**: ~120 lines

---

## PART 5: TIER 4 IMPLEMENTATION GUIDE

### CSROT (Complex Single with Real Rotation)

**What it does**: Apply plane rotation (with real cosine/sine) to complex single vectors

```c
// x_new = c*x + s*y  (c real, s real, but applied to complex vectors)
// y_new = c*y - s*x
```

**Template source**: CROT.c (simplified - no conjugate because s is real)

**Signatures**:
```c
void csrot_(const int *n, float _Complex *x, const int *incx,
           float _Complex *y, const int *incy,
           const float *c, const float *s);

void cblas_csrot(const int n, float _Complex *x, const int incx,
                float _Complex *y, const int incy,
                const float c, const float s);

void csrot_ref(const int n, float _Complex *x, const int incx,
              float _Complex *y, const int incy,
              const float c, const float s);
```

**Key differences from CROT**:
- s is real (not complex), so no conjugate needed
- Simpler multiplication: `s * (a + bi) = s*a + s*bi`

**Expected file size**: ~105 lines

---

### ZDROT (Complex Double with Real Rotation)

**What it does**: Double-precision equivalent of CSROT

**Template source**: ZROT.c (simplified - no conjugate)

**Signatures**:
```c
void zdrot_(const int *n, double _Complex *x, const int *incx,
           double _Complex *y, const int *incy,
           const double *c, const double *s);

void cblas_zdrot(const int n, double _Complex *x, const int incx,
                double _Complex *y, const int incy,
                const double c, const double s);

void zdrot_ref(const int n, double _Complex *x, const int incx,
              double _Complex *y, const int incy,
              const double c, const double s);
```

**Key differences from CSROT**:
- Use `double _Complex` and `double` instead of `float _Complex` and `float`

**Expected file size**: ~105 lines

---

## PART 6: TIER 5 IMPLEMENTATION GUIDE (INDEPENDENT)

### Modified Givens Operations

Modified Givens rotations (SROTM, DROTM, SROTMG, DROTMG) use H-matrices instead of 2×2 rotations, useful when explicit c and s are not needed.

**Complexity**: Medium (more parameters, similar structure to standard rotations)

**Rationale for placing last**:
- Not required by other operations
- Can be implemented independently
- Lower priority than basic rotations

**Algorithm parameters** (H-matrix):
```
H = [ h11  h21 ]
    [ h12  h22 ]
    
Applied as:
x' = h11*x + h21*y
y' = h12*x + h22*y
```

---

## PART 7: IMPLEMENTATION CHECKLIST

### Session 1 (This Session) - Precision Strategy ✅
- [x] Create CLANG_PRECISION_OPTIMIZATION_2026.md
- [x] Verify Clang 18.1.8 supports libquadmath + Kahan + iterative refinement
- [x] Establish Tier-based precision allocation strategy
- [x] Create rotation operations roadmap

### Session 2 (Next Session) - TIER 2 SROT Implementation
- [ ] Create srot.c using DROT.c as template
- [ ] Implement srot_ref() (single precision rotation apply)
- [ ] Implement srot() Fortran77 wrapper
- [ ] Implement cblas_srot() CBLAS wrapper
- [ ] Test against reference (compare with DROT results)
- [ ] Verify both contiguous and general stride paths

### Session 3 - TIER 2 CROT & ZROT Implementation
- [ ] Create crot.c (complex single, with conjugate handling)
- [ ] Create zrot.c (complex double, with conjugate handling)
- [ ] Test complex conjugate logic (verify -conj(s)*x formula)
- [ ] Validate against complex rotation theory

### Session 4 - TIER 3 CROTG Implementation
- [ ] Create crotg.c (complex single generator)
- [ ] Implement magnitude calculation for complex: |z| = sqrt(real² + imag²)
- [ ] Test complex rotation parameter generation
- [ ] Verify algorithm against SROTG structure

### Session 5 - TIER 3 ZROTG Implementation
- [ ] Create zrotg.c (complex double generator)
- [ ] Test double-precision complex generator
- [ ] Verify ZROTG parameters satisfy rotation property

### Session 6 - TIER 4 CSROT & ZDROT Implementation
- [ ] Create csrot.c (complex single, real rotation)
- [ ] Create zdrot.c (complex double, real rotation)
- [ ] Verify simplified (no conjugate) structure

### Session 7 - TIER 5 Modified Givens Implementation
- [ ] Create srotmg.c (single modified generator)
- [ ] Create drotmg.c (double modified generator)
- [ ] Create srotm.c (single modified apply)
- [ ] Create drotm.c (double modified apply)
- [ ] Test against original Givens operations

### Final Validation
- [ ] All 14 rotation operations compile
- [ ] All operations pass unit tests
- [ ] Performance benchmarks (compare with DROT baseline)
- [ ] Documentation complete

---

## PART 8: IMMEDIATE NEXT ACTION

**Ready to implement TIER 2 SROT.c?**

Template workflow:
1. Copy DROT.c → SROT.c
2. Replace `double` with `float`
3. Replace `fabs()` with `fabsf()`
4. Update all comments and function names
5. Test that output matches DROT results (accounting for precision difference)

**Estimated time**: 30 minutes (copy + substitute + test)

**Result**: First new rotation operation after Tier 1 generators

---

## SUMMARY TABLE

| Tier  | Operations       | Status     | Duration     | Priority                  |
| ----- | ---------------- | ---------- | ------------ | ------------------------- |
| **1** | SROTG, DROTG     | ✅ Complete | Done         | ✅ Foundational            |
| **2** | SROT, CROT, ZROT | ⏭️ Next     | 1-2 sessions | 🔴 HIGH - Blocks Tier 3    |
| **3** | CROTG, ZROTG     | ⏳ Pending  | 1-2 sessions | 🟡 MEDIUM - Enables Tier 4 |
| **4** | CSROT, ZDROT     | ⏳ Pending  | 0.5 sessions | 🟢 LOW - Specialized       |
| **5** | SROTM*, DROTM*   | ⏳ Pending  | 1 session    | 🟢 LOW - Independent       |

**Grand Total**: 14 operations, 4-6 sessions of systematic implementation


