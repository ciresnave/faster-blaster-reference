# Phase 0 Day 3 Implementation Checklist

**Goal**: Complete 5 BLAS Level 1 operations with IEEE 754 + MPFR support  
**Time Budget**: ~4 hours total  
**Status**: Infrastructure ✅ Complete, Operations ⏳ Pending

---

## 📋 Task Checklist

### ✅ TASK 1: Precision Infrastructure (30 min) — COMPLETE
- [x] `precision_types.h` — Define precision enumeration and constants
- [x] `precision_config.h` — Configuration structures for MPFR
- [x] `precision_dispatch.h` — Function pointer dispatcher interface
- [x] `precision_types.c` — Implement lookup tables and query functions
- [x] `precision_config.c` — Implement MPFR configuration builders
- [x] `precision_dispatch.c` — Implement dispatcher management
- [x] Update `CMakeLists.txt` to include precision sources
- [x] Create test framework `phase0_day3_test.c`

### 🔄 TASK 2: SAXPY Implementation (45 min) — PENDING
**File**: `src/blas/level1/saxpy.c` or split into:
- [ ] `src/blas/level1/saxpy_fp32.c` — IEEE 754 float variant
- [ ] `src/blas/level1/saxpy_fp64.c` — IEEE 754 double variant  
- [ ] `src/blas/level1/saxpy_mpfr.c` — MPFR arbitrary-precision variant (optional for Phase 0)

**Subtasks**:
- [ ] Create file structure with Doxygen headers
- [ ] Implement Fortran-compatible `saxpy_(n, alpha, x, incx, y, incy)` interface
- [ ] Implement CBLAS-compatible `cblas_saxpy(n, alpha, x, incx, y, incy)` wrapper
- [ ] Handle stride logic (positive/negative strides)
- [ ] Handle edge cases (n=0, incx=0, incy=0)
- [ ] Register with dispatcher for PRECISION_FLOAT and PRECISION_DOUBLE
- [ ] Create test file `tests/test_level1_saxpy.c` with 5+ test cases
  - [ ] Basic correctness (known output)
  - [ ] Stride test (incx=1, incx=2, incx=-1)
  - [ ] Large vector (n=100000)
  - [ ] Edge case (n=1)
  - [ ] Zero alpha (should leave y unchanged)

**Success Criteria**:
- [ ] Compiles without warnings: `-Wall -Wextra -Wpedantic`
- [ ] All tests pass
- [ ] Dispatcher correctly routes to float/double variants
- [ ] Manual trace confirms stride handling correct

---

### 🔄 TASK 3: SCOPY Implementation (30 min) — PENDING
**File**: `src/blas/level1/scopy.c`

**Operations**:
- [ ] FP32 variant: `scopy_(n, x, incx, y, incy)` — y := x (single precision)
- [ ] FP64 variant: `dcopy_(n, x, incx, y, incy)` — y := x (double precision)

**Subtasks**:
- [ ] Create file with Doxygen headers
- [ ] Implement Fortran interfaces
- [ ] Implement CBLAS wrappers
- [ ] Create tests (basic, stride, in-place copy)

**Success Criteria**:
- [ ] Compiles without warnings
- [ ] All tests pass
- [ ] Handles overlapping source/destination correctly (if required)

---

### 🔄 TASK 4: SSCAL Implementation (30 min) — PENDING
**File**: `src/blas/level1/sscal.c`

**Operations**:
- [ ] FP32 variant: `sscal_(n, alpha, x, incx)` — x := alpha*x (single precision)
- [ ] FP64 variant: `dscal_(n, alpha, x, incx)` — x := alpha*x (double precision)

**Subtasks**:
- [ ] Create file with Doxygen headers
- [ ] Implement Fortran interfaces (in-place scaling)
- [ ] Implement CBLAS wrappers
- [ ] Create tests (basic, stride, alpha=0, alpha=1, negative alpha)

**Success Criteria**:
- [ ] Compiles without warnings
- [ ] All tests pass
- [ ] In-place modification works correctly with strides

---

### 🔄 TASK 5: SDOT Implementation (45 min) — PENDING
**File**: `src/blas/level1/sdot.c`

**Operations**:
- [ ] FP32 variant: `sdot_(n, x, incx, y, incy)` → float (returns dot product)
- [ ] FP64 variant: `ddot_(n, x, incx, y, incy)` → double (returns dot product)

**Subtasks**:
- [ ] Create file with Doxygen headers
- [ ] Implement Fortran interfaces (return-by-reference or return value)
- [ ] Implement CBLAS wrappers (return by value)
- [ ] Handle stride logic for both x and y
- [ ] Create tests with known dot products
  - [ ] Orthogonal vectors (x · y = 0)
  - [ ] Identical vectors (x · x = ||x||²)
  - [ ] Different strides
  - [ ] Large vectors

**Success Criteria**:
- [ ] Compiles without warnings
- [ ] All tests pass
- [ ] Fortran and CBLAS return values match
- [ ] Dot product calculation correct to float precision

---

### 🔄 TASK 6: SNRM2 Implementation (45 min) — PENDING
**File**: `src/blas/level1/snrm2.c`

**Operations**:
- [ ] FP32 variant: `snrm2_(n, x, incx)` → float (returns Euclidean norm)
- [ ] FP64 variant: `dnrm2_(n, x, incx)` → double (returns Euclidean norm)

**Subtasks**:
- [ ] Create file with Doxygen headers
- [ ] Implement Fortran interfaces
- [ ] Implement CBLAS wrappers
- [ ] Handle overflow/underflow for very large/small values (use scaling technique)
- [ ] Create tests with known norms
  - [ ] Unit vectors (||x|| = 1)
  - [ ] Zero vector (||x|| = 0)
  - [ ] Large magnitude values
  - [ ] Small magnitude values
  - [ ] Different strides

**Success Criteria**:
- [ ] Compiles without warnings
- [ ] All tests pass
- [ ] Numerically stable (no overflow/underflow)
- [ ] Norm calculation accurate

---

### 🔄 TASK 7: Integration Tests (60 min) — PENDING
**File**: `tests/test_level1_integration.c` (or update CMakeLists.txt to auto-include all tests)

**Test Coverage**:
- [ ] All 5 operations (SAXPY, SCOPY, SSCAL, SDOT, SNRM2)
- [ ] All precisions (FP32, FP64)
- [ ] Edge cases for each operation
- [ ] Cross-operation consistency (e.g., SAXPY + SNRM2)

**Build Integration**:
- [ ] Update CMakeLists.txt to include all test files
- [ ] Configure CTest to run all tests
- [ ] Test discovery via `ctest --verbose`

**Verification**:
- [ ] `ctest` runs all tests and reports pass/fail
- [ ] Build time stays reasonable (<10 seconds for incremental builds)
- [ ] No linker errors or runtime crashes

**Success Criteria**:
- [ ] `ctest` output shows all tests passing
- [ ] Performance is acceptable (< 1ms per test)
- [ ] Coverage report shows all code paths tested

---

## 🎯 Implementation Priority

**Critical Path** (must complete for Phase 0):
1. ✅ Task 1: Precision Infrastructure
2. 🔄 Task 2: SAXPY (most fundamental operation)
3. 🔄 Task 7: Integration Tests (validates Phase 0 complete)

**High Priority** (Phase 0 operations):
- Task 3: SCOPY (simplest)
- Task 4: SSCAL (foundation for other ops)
- Task 5: SDOT (return-by-value complexity)
- Task 6: SNRM2 (numerical stability challenge)

**Flexible** (can defer to Phase 1):
- MPFR variants (use for verification only)
- Extended test coverage beyond critical paths

---

## 📊 Progress Tracking

### By Hour (Estimated)

```
Hour 0: ✅ COMPLETE
├─ Precision infrastructure: +6 files, ~600 LOC
├─ CMakeLists.txt integration: +2 lines
└─ Session: Documentation & setup

Hour 1: 🔄 SAXPY (IN PROGRESS)
├─ Create 2-3 source files: ~150 LOC
├─ Create test framework: ~100 LOC
└─ Verify dispatcher routing: manual testing

Hour 2: 🔄 SCOPY + SSCAL (PENDING)
├─ SCOPY implementation: ~75 LOC
├─ SSCAL implementation: ~75 LOC
└─ Tests: ~100 LOC

Hour 3: 🔄 SDOT + SNRM2 (PENDING)
├─ SDOT implementation: ~100 LOC
├─ SNRM2 implementation: ~125 LOC (with overflow handling)
└─ Tests: ~150 LOC

Hour 4: 🔄 Integration & Testing (PENDING)
├─ Build verification: 20 min
├─ CTest integration: 20 min
└─ Final verification: 20 min
```

**Total Code**: ~1,200 LOC of BLAS implementations + ~300 LOC of tests = 1,500 LOC by end of Phase 0

---

## 📁 Directory Structure (Target State)

```
faster-blaster-reference/
├── CMakeLists.txt ............................ [UPDATED]
│
├── include/blas_reference/
│   ├── precision_types.h ..................... [✅ NEW]
│   ├── precision_config.h .................... [✅ NEW]
│   ├── precision_dispatch.h .................. [✅ NEW]
│   └── (more headers will be added in Phase 1)
│
├── src/
│   ├── precision/ ............................ [✅ NEW DIRECTORY]
│   │   ├── precision_types.c ................. [✅ NEW]
│   │   ├── precision_config.c ................ [✅ NEW]
│   │   ├── precision_dispatch.c .............. [✅ NEW]
│   │   └── phase0_day3_test.c ................ [✅ NEW]
│   │
│   └── blas/
│       └── level1/
│           ├── saxpy.c ....................... [🔄 PENDING]
│           ├── scopy.c ....................... [🔄 PENDING]
│           ├── sscal.c ....................... [🔄 PENDING]
│           ├── sdot.c ........................ [🔄 PENDING]
│           └── snrm2.c ....................... [🔄 PENDING]
│
├── tests/
│   ├── test_level1_saxpy.c ................... [🔄 PENDING]
│   ├── test_level1_scopy.c ................... [🔄 PENDING]
│   ├── test_level1_sscal.c ................... [🔄 PENDING]
│   ├── test_level1_sdot.c .................... [🔄 PENDING]
│   ├── test_level1_snrm2.c ................... [🔄 PENDING]
│   └── test_level1_integration.c ............. [🔄 PENDING]
│
└── (Documentation files)
    ├── SESSION_SUMMARY_PHASE0_DAY3.md ........ [✅ NEW]
    ├── PHASE_0_DAY_3_IMPLEMENTATION_CHECKLIST.md [THIS FILE]
    └── PHASE_0_DAY_3_STATUS.md ............... [✅ EXISTING]
```

---

## 🚀 Starting Point: Task 2 (SAXPY)

Ready to begin Task 2? The implementation should:

1. Create `src/blas/level1/saxpy.c` with:
   ```c
   void saxpy_(const int* n, const float* alpha, const float* x, const int* incx, 
               float* y, const int* incy)
   ```

2. Implement loop with stride support:
   ```c
   for (int i = 0; i < n; i++) {
       y[iy] += alpha * x[ix];
       ix += *incx;
       iy += *incy;
   }
   ```

3. Create test with 5+ scenarios

4. Verify it works: `cmake --build . && ctest --verbose`

---

## 💡 Key Implementation Notes

### Stride Handling
- Positive stride: move forward through array
- Negative stride: move backward (useful for reversing vectors)
- Stride of 1: contiguous memory (common case, can optimize)

### Numerical Precision
- Float: 23-bit mantissa ≈ 6-7 decimal digits
- Double: 52-bit mantissa ≈ 15-17 decimal digits
- Use `fabsf()` for float comparisons in tests, `fabs()` for double

### BLAS Conventions
- **Input parameters**: Pass-by-reference (Fortran style) → pointer in C
- **Stride values**: Can be 0 (repeat element) or negative (reverse)
- **Leading dimension**: Not used in Level 1 (vectors only)

### Testing Strategy
- Use known values (avoid floating-point accumulation error in tests)
- Compare absolute and relative error
- Test with n=0, n=1, n=2, n=10, n=1000

---

## ✨ Ready to Implement!

**Next Action**: Begin Task 2 - SAXPY Implementation

Would you like me to:
1. ✏️ Create the SAXPY implementation file?
2. 📝 Create the SAXPY test file?
3. 🔧 Both with full integration?

Let me know which task to start with! 🚀

