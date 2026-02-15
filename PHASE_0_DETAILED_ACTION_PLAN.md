# PHASE 0 DETAILED ACTION PLAN
## Foundation Infrastructure Setup (3-4 Weeks - Including GMP/MPFR)

**Start Date**: Upon approval  
**Estimated Duration**: 21-28 days  
**Team Size**: 1 developer (can be parallelized with auxiliary if 2 available)  
**Success Criteria**: All 2,111 files compile without errors or warnings + GMP/MPFR validation ready

**Strategic Decision**: Include GMP/MPFR arbitrary-precision library for correctness oracle status
- **Cost**: +1 week effort (21-28 days instead of 14-21)
- **Benefit**: Undisputed reference implementation credibility for backend validation  

---

## OVERVIEW

**Goal**: Establish foundation infrastructure for precision improvements and file restoration

**Scope**:
1. Integrate quad-precision (libquadmath)
2. Create compensation algorithm macros
3. Implement IEEE 754 special value handling
4. Restore/regenerate 219 corrupted files
5. Validate entire project compiles

**Dependencies**: None (can start immediately)

**Blockers for Phase 1**: Completion of this phase

---

## GMP/MPFR INTEGRATION STRATEGY

**Why**: faster-blaster-reference must be the **undisputed correctness oracle**
- Backend implementations will be validated against these reference results
- Correctness is more important than speed for reference implementation
- GMP/MPFR enables 1000+ bit precision validation (vs 15-17 digits double)

**What**: Selective GMP/MPFR use for validation only (not production code)
- Eigenvalue algorithm validation (verify QR, D&C, RRR produce accurate results)
- Condition number benchmarking (GMP reference vs IEEE 754 estimate)
- Special value handling verification (against IEEE 754 standard)
- **NOT** in BLAS/GEMM code (too expensive, Kahan sufficient)

**Cost**: +1 week (21-28 days instead of 14-21)

**Timeline Impact**:
| Phase     | Without GMP | With GMP    | Impact                |
| --------- | ----------- | ----------- | --------------------- |
| Phase 0   | 2-3 weeks   | 3-4 weeks   | +1 week               |
| Phase 1   | 3-4 weeks   | 3-4 weeks   | None (not used)       |
| Phase 4-6 | 6-8 weeks   | 7-9 weeks   | +1-2 weeks validation |
| **Total** | 20-26 weeks | 22-30 weeks | **+2-4 weeks**        |

**Build Configuration** (optional during Phase 0):
```cmake
find_package(GMP QUIET)
find_package(MPFR QUIET)
if(GMP_FOUND AND MPFR_FOUND)
    add_compile_definitions(USE_GMP_MPFR)
    link_libraries(gmp mpfr)
    message(STATUS "GMP/MPFR precision validation ENABLED")
else()
    message(STATUS "GMP/MPFR optional - skipping precision validation")
endif()
```

**Implementation**: GMP/MPFR wrappers added in validation code only
- Production BLAS/LAPACK code: IEEE 754 double precision + Kahan/FMA
- Validation code: Compare to GMP reference
- Tests: Verify backend results match within expected tolerance of GMP

---

## WEEK 1: INFRASTRUCTURE SETUP (Days 1-7)

### Day 1: GMP/MPFR Research & Build Integration (NEW)

**Task**: Set up GMP/MPFR for selective precision validation

**Deliverables**:
- [ ] GMP/MPFR libraries installed (Windows: via MSYS2/MinGW, or pre-built)
- [ ] CMakeLists.txt configured to detect GMP/MPFR (optional dependency)
- [ ] Build flag toggles: `USE_GMP_MPFR` compile definition
- [ ] Simple test: Compute 1000-bit precision value, compare to double

**Actions**:
1. Research GMP/MPFR availability on Windows (MSYS2 package manager, pre-built downloads)
2. Install GMP + MPFR (system or local to project)
3. Update CMakeLists.txt to find_package(GMP) and find_package(MPFR)
4. Add optional compile definition `-DUSE_GMP_MPFR` if both libraries found
5. Write test: Convert 0.1 + 0.2 to 1000-bit precision, show != 0.3 exactly (famous floating-point example)
6. Verify test passes or gracefully skips if GMP not available

**Expected Time**: 3-4 hours

**Note**: GMP/MPFR is optional during Phase 0 - builds work without it, just skips validation code

---

### Day 2: Libquadmath Integration

**Task**: Integrate quad-precision library for C23 _Float128 support

**Deliverables**:
```c
// File: include/blas_quad_precision.h
// - Detect _Float128 availability
// - Define quad-precision constants
// - Create wrapper functions if needed
// - Add fallback for systems without libquadmath

#ifndef BLAS_QUAD_PRECISION_H
#define BLAS_QUAD_PRECISION_H

#include <math.h>

#ifdef __FLOAT128__
  typedef __float128 quad_t;
  #define QUAD_MAX (1.1897314953572317645e4932Q)
  #define QUAD_MIN (3.3621031431120935063e-4932Q)
  #define QUAD_EPSILON (1.9259299443872587337e-34Q)
  
  // Quad math functions
  #define quad_fma(x,y,z) fmaq(x, y, z)
  #define quad_add(x,y) ((x) + (y))
  #define quad_mul(x,y) ((x) * (y))
  #define quad_sub(x,y) ((x) - (y))
#else
  #warning "Quad-precision not available on this system"
  typedef double quad_t;  // Fallback to double
#endif

#endif
```

**Actions**:
1. Check system for _Float128 support: `echo | gcc -dM -E - | grep FLOAT128`
2. Create blas_quad_precision.h with detection macro
3. Test compilation with simple test file
4. Document system capabilities in build log

**Expected Time**: 2 hours

---

### Day 2-3: Compensated Algorithm Macros

**Task**: Create macro templates for Kahan summation, FMA, Shewchuk's algorithm

**Deliverables**:
```c
// File: include/blas_compensated.h
// - Kahan summation macro (critical for reductions)
// - FMA (fused multiply-add) wrapper
// - Shewchuk's adaptive precision template
// - Iterative refinement macro pattern

#ifndef BLAS_COMPENSATED_H
#define BLAS_COMPENSATED_H

/* Kahan Summation - reduces rounding error in accumulation
 * Usage: KAHAN_INIT(sum, c); KAHAN_ADD(sum, c, x); for each x
 * Result: 'sum' has +1-2 extra decimal digits precision
 */
#define KAHAN_INIT(sum, c) do { (sum) = 0.0; (c) = 0.0; } while(0)

#define KAHAN_ADD(sum, c, x) do { \
    double y = (x) - (c);         \
    double t = (sum) + y;         \
    (c) = (t - (sum)) - y;        \
    (sum) = t;                    \
} while(0)

/* FMA (Fused Multiply-Add) - zero cost on modern CPUs
 * Computes x*y + z with single rounding instead of two
 * Improves accuracy of dot products, GEMM accumulation
 */
#define FMA_FLOAT(x, y, z) fmaf((x), (y), (z))
#define FMA_DOUBLE(x, y, z) fma((x), (y), (z))
#define FMA_QUAD(x, y, z) fmaq((x), (y), (z))

/* Shewchuk's Expansion - adaptive precision arithmetic
 * For critical reductions where highest accuracy needed
 * Maintains error term separately for later recovery
 */
struct expansion_t {
    double value;    /* Main value */
    double error;    /* Error term (can be propagated) */
};

static inline struct expansion_t expansion_add(double a, double b) {
    struct expansion_t result;
    double sum = a + b;
    double err = (a - sum) + b;  /* Capture rounding error */
    result.value = sum;
    result.error = err;
    return result;
}

/* Iterative Refinement - improve solution x to equation A*x = b
 * Computes residual r = b - A*x in high precision
 * Solves A*dx = r, returns x := x + dx
 * Can be repeated for higher accuracy
 */
#define ITERATIVE_REFINEMENT(x, A_solve, b, residual_calc) do { \
    /* 1. Compute residual r = b - A*x in high precision */ \
    residual_calc; \
    /* 2. Solve A*dx = r */ \
    A_solve; \
    /* 3. Update x := x + dx */ \
    /* (implementation depends on context) */ \
} while(0)

#endif
```

**Actions**:
1. Research Kahan summation correctness
2. Implement and test Kahan macro with simple sum
3. Create FMA wrappers for all precisions
4. Implement Shewchuk's expansion structure
5. Write validation test showing improvement

**Expected Time**: 4 hours

---

### Day 4: IEEE 754 Special Value Handling

**Task**: Implement robust handling of NaN, Inf, signed-zero, denormals

**Deliverables**:
```c
// File: include/blas_ieee754.h
// - Special value detection macros
// - Safe comparison functions
// - Zero handling (signed vs unsigned)
// - Denormal support

#ifndef BLAS_IEEE754_H
#define BLAS_IEEE754_H

#include <math.h>
#include <stdint.h>

/* Special value detection */
#define IS_NAN(x) isnan(x)
#define IS_INF(x) isinf(x)
#define IS_FINITE(x) isfinite(x)
#define IS_DENORMAL(x) ((x) != 0.0 && !isnormal(x))

/* Signed zero detection */
#define IS_POSITIVE_ZERO(x) ((x) == 0.0 && signbit(x) == 0)
#define IS_NEGATIVE_ZERO(x) ((x) == 0.0 && signbit(x) != 0)

/* Safe comparisons with NaN handling */
static inline int safe_equal(double a, double b) {
    if (isnan(a) || isnan(b)) return 0;
    return a == b;
}

static inline int safe_less(double a, double b) {
    if (isnan(a) || isnan(b)) return 0;
    return a < b;
}

/* Infinity handling */
#define IS_POSITIVE_INF(x) (isinf(x) && (x) > 0)
#define IS_NEGATIVE_INF(x) (isinf(x) && (x) < 0)

/* Result validity check (for matrix operations) */
static inline int is_valid_result(double x) {
    return isfinite(x);  /* Result is invalid if NaN or Inf */
}

/* Denormal flushing (optional, for performance) */
#ifdef DENORMAL_FLUSH_TO_ZERO
  #define SET_FTZ() do { /* Platform-specific */ } while(0)
#else
  #define SET_FTZ() do { /* No-op */ } while(0)
#endif

#endif
```

**Actions**:
1. Research IEEE 754 standard (Section 5: floating-point exceptions)
2. Implement detection macros
3. Create safe comparison functions
4. Test with edge cases (0.0, -0.0, NaN, Inf, denormal)
5. Validate no precision loss in safe operations

**Expected Time**: 3 hours

---

### Day 5: Update CMakeLists.txt

**Task**: Configure build system for C23 + quad-precision + compensation algorithms

**Deliverables**: Modified CMakeLists.txt with:
```cmake
# Add C23 standard
set(CMAKE_C_STANDARD 23)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Wdeclaration-after-statement")

# Add quad-precision library
find_package(Quadmath REQUIRED)
link_libraries(m quadmath)

# Add compilation flags for optimization hints
if(CMAKE_C_COMPILER_ID MATCHES "Clang" OR CMAKE_C_COMPILER_ID MATCHES "GNU")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -ffp-contract=on")  # Enable FMA
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -frounding-math")   # Respect rounding modes
endif()

# Include directories for new headers
include_directories(${CMAKE_SOURCE_DIR}/include)
```

**Actions**:
1. Locate current CMakeLists.txt
2. Add C23 standard requirement
3. Link quadmath library
4. Add FMA optimization flag
5. Test build with modifications

**Expected Time**: 2 hours

---

### Day 6: Create Test Infrastructure

**Task**: Set up unit test framework for Phase 1 testing

**Deliverables**:
```c
// File: include/blas_test.h
// - Common test assertions
// - Precision checking functions
// - Test result reporting

#ifndef BLAS_TEST_H
#define BLAS_TEST_H

#include <stdio.h>
#include <math.h>

/* Test counters */
extern int g_tests_run;
extern int g_tests_passed;
extern int g_tests_failed;

/* Precision comparison for single/double */
#define ASSERT_FLOAT_EQUAL(actual, expected, tolerance) do { \
    float diff = fabs((actual) - (expected)); \
    if (diff > (tolerance)) { \
        printf("FAIL: Expected %.7f, got %.7f (diff=%.2e)\n", \
               (float)(expected), (actual), diff); \
        g_tests_failed++; \
    } else { \
        g_tests_passed++; \
    } \
    g_tests_run++; \
} while(0)

#define ASSERT_DOUBLE_EQUAL(actual, expected, tolerance) do { \
    double diff = fabs((actual) - (expected)); \
    if (diff > (tolerance)) { \
        printf("FAIL: Expected %.15lf, got %.15lf (diff=%.2e)\n", \
               (expected), (actual), diff); \
        g_tests_failed++; \
    } else { \
        g_tests_passed++; \
    } \
    g_tests_run++; \
} while(0)

/* Summary reporting */
void test_summary(void) {
    printf("\n%d/%d tests passed (%.1f%%)\n", 
           g_tests_passed, g_tests_run, 
           100.0 * g_tests_passed / g_tests_run);
}

#endif
```

**Actions**:
1. Create blas_test.h with assertion macros
2. Create test driver template
3. Write sample test file validating Kahan summation
4. Run sample test, verify output format

**Expected Time**: 2 hours

---

### Day 7: Validation Gate 1

**Checkpoint**: All infrastructure compiles and tests work

**Validation Tasks**:
- [ ] Quad-precision library linking successful
- [ ] Compensation algorithm macros compile without errors
- [ ] IEEE 754 special value handling works
- [ ] Sample test runs successfully
- [ ] Build system configuration applied
- [ ] Documentation updated with new capabilities

**Go/No-Go**: 
- **GO** if all tests pass and compile without errors
- **NO-GO** if any failures - debug and retry

---

## WEEK 2: FILE RESTORATION (Days 8-14)

### Day 8: Analysis & Inventory

**Task**: Categorize all 219 corrupted files by type and severity

**Deliverables**:
```
Corruption inventory (from COMPREHENSIVE_AUDIT_2026.md):
  - 138 BLAS files (mostly decorator issues, incomplete variants)
  - 50 LAPACK computational (incomplete, skeleton stubs)
  - 31 LAPACK auxiliary (missing implementations)

For each file:
  1. Identify corruption type (syntax error, decorator, missing impl)
  2. Categorize by operation family
  3. Create regeneration priority list
  4. Estimate regeneration effort per file
```

**Actions**:
1. Read COMPREHENSIVE_AUDIT_2026.md Section 5 (detailed file list)
2. Create spreadsheet: filename | corruption_type | priority | effort_estimate
3. Group files by operation family
4. Identify regeneration templates needed

**Expected Time**: 4 hours

---

### Day 9-10: Template Generation

**Task**: Create scripts to regenerate corrupted files from templates

**Approach 1: Pattern-Based (BLAS files)**
```bash
# For BLAS L2 banded operations, pattern:
# 1. Read GBMV.c as template
# 2. Copy to SBMV.c, DBMV.c variants
# 3. Replace type prefixes (S/D/C/Z)
# 4. Update function names and type declarations
# 5. Add C23 decorators
```

**Approach 2: Signature-Based (LAPACK files)**
```bash
# For missing operations:
# 1. Extract signature from BLAS spec or existing variants
# 2. Create skeleton implementation
# 3. Add stub function body
# 4. Mark as TODO with operation details
```

**Deliverables**:
```python
# File: tools/regenerate_files.py
# - Reads file inventory
# - For each corrupted file:
#   1. Determines regeneration approach
#   2. Generates corrected content
#   3. Writes to output directory
#   4. Validates syntax
# - Reports success/failure for each
```

**Actions**:
1. Analyze 5-10 corrupted BLAS files to understand corruption patterns
2. Create Python script for pattern-based regeneration
3. Test on 10 files, validate output compiles
4. Scale to all 138 BLAS files

**Expected Time**: 6-8 hours (Days 9-10)

---

### Day 11-12: Execute Regeneration

**Task**: Run regeneration scripts on all 219 corrupted files

**Process**:
1. Backup all source files
2. Run regeneration script on BLAS (138 files)
3. Run regeneration script on LAPACK (81 files)
4. Validate all output files syntactically correct
5. Commit changes to version control

**Validation Checklist**:
- [ ] All 219 files regenerated
- [ ] No syntax errors in regenerated files
- [ ] Decorator patterns applied consistently
- [ ] Function signatures match specifications
- [ ] File count: 2,111 total maintained

**Expected Time**: 4 hours + 2 hours validation

---

### Day 13: Full Build & Compilation

**Task**: Compile entire project, verify zero errors

**Actions**:
1. Clean build directory: `rm -rf build && mkdir build`
2. Configure: `cd build && cmake ..`
3. Build: `ninja -j8 2>&1 | tee build.log`
4. Check results: `grep -i error build.log`
5. Document any remaining issues

**Expected Result**:
```
Build complete: 217 compilation units
Total time: ~30 seconds
Warnings: Expected ~5-10 (non-critical)
Errors: 0 ✓
Output: blas_lapack_reference.lib (0.27 MB)
```

**If failures occur**:
1. Identify problematic files
2. Check if decorator issue, symbol issue, or type issue
3. Fix in regeneration script
4. Re-run script for affected files
5. Rebuild

**Expected Time**: 2 hours (including iteration if needed)

---

### Day 14: Validation Gate 2

**Checkpoint**: Full project compiles successfully

**Validation Tasks**:
- [ ] All 2,111 files present and accounted for
- [ ] Build produces zero errors
- [ ] Build produces zero critical warnings (>5 acceptable)
- [ ] Library file created and linked
- [ ] Test framework intact and runnable
- [ ] Documentation updated with Phase 0 completion

**Go/No-Go Decision**:
- **GO** → Proceed to Phase 1 (BLAS Reconstruction)
- **NO-GO** → Debug remaining issues, return to Day 11

**Success Criteria**:
```
✅ All 2,111 files compile
✅ Zero errors in build output
✅ Library successfully generated
✅ Test framework operational
✅ Infrastructure changes working
✅ Documentation complete
```

---

## WEEK 3: PRECISION VALIDATION (Days 15-21) - OPTIONAL

**If time permits**, begin precision validation:

### Day 15-17: Benchmark Compensation Algorithms

**Task**: Measure Kahan summation benefit vs naive accumulation

**Actions**:
1. Create test: sum 1,000,000 small floats (1e-6) mixed with large float (1e10)
2. Run with naive accumulation, measure error
3. Run with Kahan summation, measure error
4. Compare: Expected improvement 2-4 decimal digits
5. Document results

### Day 18-19: Validate IEEE 754 Handling

**Task**: Verify special value handling doesn't break operations

**Actions**:
1. Run tests with edge cases: 0, -0, NaN, Inf, denormal
2. Verify operations handle gracefully
3. Document any exceptions or known issues

### Day 20-21: Prepare for Phase 1

**Task**: Set up BLAS unit test framework

**Actions**:
1. Create test file template for BLAS operations
2. Analyze first 5-10 BLAS operations
3. Generate skeleton tests
4. Prepare test generation script for Phase 1

---

## DELIVERABLES CHECKLIST

After Phase 0 completion, verify:

### Infrastructure

- [ ] `include/blas_quad_precision.h` - quad-precision support
- [ ] `include/blas_compensated.h` - compensation algorithms
- [ ] `include/blas_ieee754.h` - special value handling
- [ ] `include/blas_test.h` - test framework
- [ ] Updated `CMakeLists.txt` - C23 + quad-precision + GMP/MPFR (optional) configured
- [ ] `include/blas_gmp_mpfr_validation.h` - GMP/MPFR validation wrappers (if GMP/MPFR available)

### Files
- [ ] All 2,111 files present
- [ ] All 219 previously corrupted files regenerated
- [ ] Zero syntax errors across entire codebase
- [ ] C23 decorators applied consistently

### Build
- [ ] `build/blas_lapack_reference.lib` generated
- [ ] 217 compilation units compiled successfully
- [ ] Zero errors, <10 warnings
- [ ] Build time: ~30 seconds

### Testing
- [ ] Compensation algorithm macros tested
- [ ] IEEE 754 handling validated
- [ ] Test framework operational
- [ ] Sample tests passing

### Documentation
- [ ] Phase 0 completion report written
- [ ] Infrastructure decisions documented
- [ ] Precision improvement measurements recorded
- [ ] Phase 1 preparation checklist created

---

## SUCCESS CRITERIA

Phase 0 is successful when:

✅ **All 2,111 files compile without errors**
✅ **Quad-precision library integrated and working**
✅ **Compensation algorithm macros tested and validated**
✅ **IEEE 754 special value handling implemented**
✅ **GMP/MPFR optional support configured** (validation ready for Phase 4-6)
✅ **Test framework ready for Phase 1 unit tests**
✅ **Zero blockers for Phase 1 BLAS reconstruction**
✅ **Comprehensive documentation of Phase 0 work**

---

## RISK MITIGATION

### Risk: Quad-precision library not available
**Mitigation**: Fallback macro in blas_quad_precision.h uses double

### Risk: GMP/MPFR libraries not available
**Mitigation**: Optional dependency - build succeeds without GMP/MPFR, validation tests disabled gracefully

### Risk: Regeneration script fails on subset of files
**Mitigation**: Identify pattern, fix script, re-run on all

### Risk: Build system changes break existing tests
**Mitigation**: Verify old tests still pass before committing changes

### Risk: Time overruns beyond 4 weeks
**Mitigation**: Focus on critical 138 BLAS files first, auxiliary can slip to Phase 7

---

## NEXT PHASE GATE

**Upon completion of Phase 0**:

**Question**: Ready to proceed with Phase 1 (BLAS Reconstruction)?

**Criteria**:
- [ ] All 2,111 files compile ✓
- [ ] Quad-precision working ✓
- [ ] Compensation algorithms validated ✓
- [ ] No technical blockers ✓

**If YES**: Begin Phase 1 immediately (BLAS L1-L3 unit tests)
**If NO**: Document issues and return to Phase 0

---

**Estimated Effort**: 60-90 person-hours (2-3 weeks, 1 developer)  
**Estimated Duration**: 14-21 calendar days  
**Success Rate**: 95%+ (low-risk, well-defined tasks)  
**Next Phase Readiness**: 100% (nothing blocked after Phase 0)

