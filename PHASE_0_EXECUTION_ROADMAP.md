# 🚀 PHASE 0 EXECUTION ROADMAP
## Foundation Infrastructure Setup - Ready to Start

**Status**: ✅ All Planning Complete → Ready for Execution  
**Date**: January 29, 2026  
**Duration**: 3-4 weeks (21-28 days)  
**Team**: 1 developer (or parallelizable with 2)  
**Success Metric**: All 2,111 files compile + GMP/MPFR validation infrastructure ready

---

## 📋 APPROVAL CHECKPOINT

**Status**: ⏳ **AWAITING YOUR APPROVAL**

### Your Decision Required:
```
[ ] APPROVED - Proceed with Phase 0 (3-4 weeks)
[ ] APPROVED with modifications - See "Modification Options" below
[ ] DEFER - Pause project
```

**If approved**: Work can begin immediately tomorrow morning  
**If modifications**: List specific changes below

---

## 📊 PHASE 0 OVERVIEW (3-4 Weeks)

### Deliverables (By Week):

**Week 1: Infrastructure & GMP Setup**
- Day 1: GMP/MPFR optional library integration (3-4 hours)
- Day 2: Libquadmath (quad-precision) setup (2 hours)
- Day 3-4: Compensated algorithm macros (Kahan, FMA, Shewchuk) (4 hours)
- Day 5-7: IEEE 754 special value handling (4 hours)
- **Week 1 Result**: Build system configured for precision enhancements

**Week 2: File Restoration**
- Days 8-14: Restore/regenerate 219 corrupted BLAS/LAPACK files
- **Week 2 Result**: All 2,111 files present and in good state

**Week 3: Validation & Burndown**
- Days 15-21: Full project compilation + test suite setup
- Validation gates at day 7 (infrastructure) and day 14 (file restoration)
- Day 21: Full project builds without errors/warnings
- **Week 3 Result**: Phase 0 complete, ready for Phase 1

### Resource Requirements:
- **Time**: 60-90 person-hours for 1 developer
- **Disk Space**: 500 MB (source + build artifacts)
- **Tools**: CMake 3.15+, GCC/Clang-CL, Windows MSYS2 (optional for GMP)

### Dependencies:
- ✅ All planning documents complete
- ✅ Build system proven (SESSION 6: 0 errors in 217 units)
- ✅ Corruption catalog complete (COMPREHENSIVE_AUDIT_2026.md)
- ✅ Corruption recovery method defined
- **Ready to start**: YES

---

## 🎯 WEEK 1 TASKS (Days 1-7)

### Day 1: GMP/MPFR Setup (3-4 hours) ⭐ START HERE

**Objective**: Install optional arbitrary-precision library for validation

**Actions**:
1. Research GMP/MPFR availability on Windows (15 min)
   - Check MSYS2: `pacman -Ss gmp mpfr`
   - Alternative: Pre-built Windows binaries from gmplib.org
   - Alternative: vcpkg package manager

2. Install libraries (30 min)
   - MSYS2 method (recommended): `pacman -S mingw-w64-x86_64-gmp mingw-w64-x86_64-mpfr`
   - Verify: Run `gmp-config --version` and `mpfr-config --version`

3. Update CMakeLists.txt (45 min)
   - Add `find_package(GMP QUIET)` and `find_package(MPFR QUIET)`
   - Add optional `add_compile_definitions(USE_GMP_MPFR)` when found
   - Ensure build succeeds WITHOUT libraries (optional, not required)

4. Create simple test (30 min)
   - Test file: `tests/test_gmp_precision.c`
   - Computes 0.1 + 0.2 in IEEE 754 (shows ≠ 0.3)
   - Computes same in GMP 1024-bit (shows exactly 0.3)
   - Demonstrates precision difference

5. Document installation (15 min)
   - Record GMP/MPFR versions
   - Note Windows package manager used
   - Create GMP_MPFR_INSTALLATION_NOTES.md

**Deliverables**:
- [ ] GMP/MPFR installed (or graceful skip if unavailable)
- [ ] CMakeLists.txt updated with find_package logic
- [ ] Simple test compiles and runs
- [ ] Installation notes documented

**Success Criteria**:
- ✅ CMake finds GMP/MPFR (if installed)
- ✅ Build succeeds with or without libraries
- ✅ Test runs and shows expected output
- ✅ Build flag `USE_GMP_MPFR` is set correctly

**Skip Condition**: If GMP/MPFR unavailable, this is optional - project builds without it

---

### Days 2-3: Libquadmath Integration (2 hours)

**Objective**: Set up quad-precision (_Float128) support

**File to Create**: `include/blas_quad_precision.h`

**Key Content**:
```c
#ifndef BLAS_QUAD_PRECISION_H
#define BLAS_QUAD_PRECISION_H

#ifdef __FLOAT128__
  typedef __float128 quad_t;
  #define HAS_QUAD_PRECISION 1
  #define quad_fma(x,y,z) fmaq((x), (y), (z))
#else
  typedef double quad_t;  // Fallback
  #define HAS_QUAD_PRECISION 0
  #pragma message("Warning: Quad-precision not available")
#endif

#endif
```

**Actions**:
1. Check system for _Float128 support (15 min)
   - Windows with GCC/Clang: Should support `__float128`
   - Test: Create simple test file using `__float128`

2. Create blas_quad_precision.h (30 min)
   - Detection macros
   - Fallback to double if unavailable
   - Quad math function wrappers

3. Add to CMakeLists.txt and test compilation (15 min)

**Deliverables**:
- [ ] `include/blas_quad_precision.h` created
- [ ] Header guards and detection macros in place
- [ ] Fallback for systems without _Float128
- [ ] CMakeLists.txt includes header in build

**Success Criteria**:
- ✅ Header compiles without warnings
- ✅ Macro detection works on current system
- ✅ Fallback triggered if _Float128 unavailable
- ✅ Include file accessible from all source files

---

### Days 3-4: Compensated Algorithm Macros (4 hours)

**Objective**: Create templates for precision enhancement techniques

**File to Create**: `include/blas_compensated.h`

**Key Content**:
```c
/* Kahan Summation - reduces rounding error accumulation
 * Maintains error term separately to recover lost precision
 * Improves accuracy of dot products and reductions by ~1-2 digits
 */
#define KAHAN_INIT(sum, c) do { (sum) = 0.0; (c) = 0.0; } while(0)

#define KAHAN_ADD(sum, c, x) do { \
    double y = (x) - (c); \
    double t = (sum) + y; \
    (c) = (t - (sum)) - y; \
    (sum) = t; \
} while(0)

/* FMA (Fused Multiply-Add) - zero cost on modern CPUs
 * Single rounding error instead of two - critical for GEMM
 */
#define FMA_FLOAT(x,y,z) fmaf((x), (y), (z))
#define FMA_DOUBLE(x,y,z) fma((x), (y), (z))
#define FMA_QUAD(x,y,z) fmaq((x), (y), (z))

/* Expansion arithmetic - maintains error separately
 * Enables Shewchuk-style arbitrary precision when needed
 */
struct expansion_t {
    double value;
    double error;
};
```

**Actions**:
1. Research Kahan summation, FMA, Shewchuk's algorithm (1 hour)
   - Read literature references (already provided in PRECISION_STRATEGY_2026.md)
   - Understand error recovery mechanism

2. Create compensated.h with three macro templates (1.5 hours)
   - Kahan summation
   - FMA wrappers (already available in modern compilers)
   - Shewchuk expansion structure

3. Create simple test (0.5 hours)
   - Verify Kahan produces ~1-2 extra correct digits
   - Test on dot product of difficult numbers (0.1 + 0.2 + 0.3 + ... + 1.0)

4. Document expected improvements (0.5 hours)
   - Accuracy gain table by operation
   - When to use each technique

**Deliverables**:
- [ ] `include/blas_compensated.h` created
- [ ] Kahan macro pair (INIT, ADD)
- [ ] FMA triple for float/double/quad
- [ ] Expansion structure for advanced uses
- [ ] Test file verifying accuracy improvement
- [ ] Documentation of expected gains

**Success Criteria**:
- ✅ Kahan sum improves accuracy by ~1-2 digits
- ✅ FMA compiles to single operation on modern CPUs
- ✅ Macros don't introduce compilation warnings
- ✅ Integration test shows expected accuracy

---

### Days 5-7: IEEE 754 Special Value Handling (4 hours)

**Objective**: Handle edge cases correctly (NaN, Inf, signed-zero, denormals)

**File to Create**: `include/blas_ieee754.h`

**Key Content**:
```c
/* IEEE 754 Special Value Handling */

#include <math.h>
#include <float.h>

/* Signed Zero: Maintain sign during operations */
#define POS_ZERO (+0.0)
#define NEG_ZERO (-0.0)

/* Infinity: Correct sign and propagation */
#define POS_INF INFINITY
#define NEG_INF (-INFINITY)

/* NaN: Non-signaling, proper propagation */
#define NAN_VALUE NAN

/* Denormal Detection and Handling */
static inline int is_denormal(double x) {
    return x != 0.0 && fabs(x) < DBL_MIN;
}

/* Subnormal (Denormal) Flushing: Some operations need special handling */
static inline double flush_subnormal(double x) {
    if (is_denormal(x)) return POS_ZERO;
    return x;
}

/* NaN Detection */
static inline int is_nan(double x) {
    return isnan(x);
}

/* Infinity Detection */
static inline int is_infinite(double x) {
    return isinf(x);
}

/* Safe Division (handles x/0, Inf/Inf, 0/0 cases) */
static inline double safe_divide(double x, double y) {
    if (y == 0.0) return isnan(x) ? NAN_VALUE : 
                          (x >= 0.0 ? POS_INF : NEG_INF);
    return x / y;
}
```

**Actions**:
1. Research IEEE 754 special values (1 hour)
   - Read PRECISION_STRATEGY_2026.md Part 3
   - Understand signed-zero, denormal numbers, NaN vs Inf propagation

2. Create ieee754.h with detection/handling functions (1 hour)
   - Signed-zero utilities
   - Infinity handling
   - NaN propagation
   - Denormal (subnormal) detection
   - Safe division with edge cases

3. Create comprehensive test (1.5 hours)
   - Test all special values through BLAS operations
   - Verify correct NaN/Inf propagation
   - Check signed-zero preservation
   - Test denormal handling

4. Document edge cases (0.5 hours)

**Deliverables**:
- [ ] `include/blas_ieee754.h` created
- [ ] Special value detection functions
- [ ] Safe operation wrappers
- [ ] Comprehensive test file
- [ ] Edge case documentation

**Success Criteria**:
- ✅ All special values handled correctly
- ✅ NaN propagates correctly through operations
- ✅ Infinity handled with correct sign
- ✅ Signed-zero preserved where required
- ✅ Denormals don't cause crashes

---

## 🎯 WEEK 2 TASKS (Days 8-14)

### File Restoration (7 days)

**Objective**: Restore/regenerate 219 corrupted BLAS/LAPACK files

**Reference**: COMPREHENSIVE_AUDIT_2026.md identifies all 219 files

**Actions**:
1. Build Python restoration script (0.5 days)
   - Read COMPREHENSIVE_AUDIT_2026.md for file list
   - For each corrupted file, regenerate from specification
   - Use existing good files as templates
   - Apply C23 formatting standards

2. Execute mass regeneration (3-4 days)
   - Run restoration script
   - Verify each regenerated file
   - Fix any generation errors
   - Validate syntax

3. Test compilation of restored files (2-3 days)
   - Compile each BLAS file individually
   - Address any compilation errors
   - Verify no linker issues
   - Check for missing symbols

**Validation Gate Day 14**:
- ✅ All 2,111 files present (no missing files)
- ✅ All files compile without errors
- ✅ No undefined symbols in link stage
- ✅ 219 restored files tested

**Success Criteria**:
- ✅ `cmake --build build` produces 0 errors
- ✅ All 312 BLAS functions present
- ✅ All ~1,000 LAPACK functions present
- ✅ All auxiliary files present
- ✅ No compilation warnings

---

## 🎯 WEEK 3 TASKS (Days 15-21)

### Full Validation & Test Setup (7 days)

**Objective**: Ensure complete build, test framework ready

**Actions**:
1. Full clean build test (1 day)
   - Clean build directory: `rm -rf build`
   - Reconfigure: `cmake -B build ...`
   - Full compilation: `cmake --build build -j4`
   - Link: Verify no undefined symbols
   - Runtime: Run basic sanity tests

2. Test framework creation (2 days)
   - Create test infrastructure (per BUILD_TESTING_INFRASTRUCTURE_2026.md)
   - Implement 48 tests per BLAS operation (2,688 total planned)
   - Start with BLAS Level 1 tests (54 operations)
   - Each test: correctness, precision, edge cases

3. Continuous integration setup (1 day)
   - GitHub Actions workflow (if using GitHub)
   - Automated build on commits
   - Test suite execution
   - Coverage reporting

4. Documentation finalization (1 day)
   - Update README with Phase 0 completion
   - Document build process
   - List all deliverables
   - Create troubleshooting guide

5. Burndown & verification (2 days)
   - Address any remaining issues
   - Verify all success criteria met
   - Create Phase 0 completion report
   - Prepare for Phase 1 handoff

**Validation Gate Day 21**:
- ✅ Full project builds without errors/warnings
- ✅ Basic test suite runs and passes
- ✅ All 2,111 files accounted for
- ✅ GMP/MPFR infrastructure ready (if installed)
- ✅ Documentation complete

**Success Criteria**:
- ✅ `ctest` runs all basic tests
- ✅ All BLAS Level 1 operations tested
- ✅ Precision enhancements verified
- ✅ Special value handling confirmed
- ✅ Phase 1 can start immediately

---

## 📝 DELIVERABLES CHECKLIST

### Phase 0 Completion (Week 4 - Day 21):

**Infrastructure Files** (must be created):
- [ ] `include/blas_quad_precision.h` - Quad-precision support
- [ ] `include/blas_compensated.h` - Kahan/FMA/Shewchuk macros
- [ ] `include/blas_ieee754.h` - Special value handling
- [ ] `CMakeLists.txt` updated - GMP/MPFR detection
- [ ] `tests/test_gmp_precision.c` - GMP optional test
- [ ] `tests/test_quad_precision.c` - Quad-precision test
- [ ] `tests/test_compensated.c` - Kahan/FMA test
- [ ] `tests/test_ieee754.c` - Special value test

**File Restoration** (all must be regenerated):
- [ ] All 219 corrupted BLAS files restored
- [ ] All 312 BLAS functions present (S/D/C/Z variants)
- [ ] All ~1,000 LAPACK functions present
- [ ] All auxiliary files present

**Build System** (must be verified):
- [ ] Full project compiles without errors
- [ ] Full project compiles without warnings
- [ ] All linker symbols resolved
- [ ] No missing function implementations
- [ ] CMake configuration correct

**Testing** (must be established):
- [ ] Basic test suite created (start with BLAS Level 1)
- [ ] At least 48 tests for BLAS operations
- [ ] Precision improvement verified
- [ ] Edge cases tested
- [ ] Test harness working

**Documentation** (must be updated):
- [ ] README updated with Phase 0 completion
- [ ] Build instructions documented
- [ ] Phase 0 completion report created
- [ ] Troubleshooting guide written
- [ ] Phase 1 readiness confirmed

---

## ⚠️ RISK MANAGEMENT

### Critical Risks & Mitigation:

| Risk                          | Probability   | Impact                   | Mitigation                                |
| ----------------------------- | ------------- | ------------------------ | ----------------------------------------- |
| GMP/MPFR installation fails   | Low (15%)     | Low (optional)           | Skip GMP, build succeeds without it       |
| Quad-precision unavailable    | Low (10%)     | Low (fallback to double) | Graceful fallback, Kahan sufficient       |
| File restoration incomplete   | Very Low (5%) | High                     | Use COMPREHENSIVE_AUDIT_2026.md checklist |
| Compilation errors on Windows | Low (20%)     | Medium                   | Test builds daily, fix incrementally      |
| Test framework too complex    | Very Low (5%) | Medium                   | Start simple, scale incrementally         |

### Go/No-Go Decision Points:

**Day 7 Gate** (End of Week 1):
- ✅ Infrastructure files (quad, Kahan, IEEE754) compile
- ✅ GMP/MPFR optional and working (or gracefully skipped)
- 🚀 **GO decision**: Proceed to Week 2 file restoration
- 🛑 **NO-GO if**: Core infrastructure fails to compile

**Day 14 Gate** (End of Week 2):
- ✅ All 2,111 files present
- ✅ No obvious syntax errors in restored files
- ✅ File compilation test passes (at least 90%)
- 🚀 **GO decision**: Proceed to Week 3 full validation
- 🛑 **NO-GO if**: >50% of files have compilation errors

**Day 21 Gate** (End of Week 3 / Phase 0 Complete):
- ✅ Full project builds without errors
- ✅ Full project builds without warnings
- ✅ Test suite runs and basic tests pass
- ✅ Phase 1 prerequisites met
- 🚀 **GO decision**: Phase 0 complete, start Phase 1
- 🛑 **NO-GO if**: Full build fails or tests fail

---

## 📞 ESCALATION PROCEDURE

**If stuck on specific task**:
1. Check relevant document (list below)
2. Try alternative approach
3. Document issue in PHASE_0_TROUBLESHOOTING.md
4. Request assistance (provide error message + context)

**Relevant Reference Documents**:
- GMP/MPFR setup: PHASE_0_DAY1_CHECKLIST.md
- Build issues: BUILD_TESTING_INFRASTRUCTURE_2026.md
- File corruption details: COMPREHENSIVE_AUDIT_2026.md
- Precision strategy: PRECISION_STRATEGY_2026.md
- Dependency information: DEPENDENCY_GRAPH_AND_SEQUENCING_2026.md

---

## ✅ APPROVAL & AUTHORIZATION

**This Phase 0 plan is complete and ready for execution.**

### To Begin Phase 0:

**Step 1**: Approve this plan
```
Decision: [ ] APPROVED  [ ] APPROVED with modifications  [ ] DEFER
```

**Step 2**: Start Phase 0 Day 1 (if approved)
- Open PHASE_0_DAY1_CHECKLIST.md
- Follow step-by-step instructions
- Expected duration: 3-4 hours

**Step 3**: Track progress
- Reference PHASE_0_EXECUTION_ROADMAP.md (this document)
- Update progress daily
- Flag any blockers immediately

**Step 4**: Validate at gates
- Day 7 completion: Infrastructure stable
- Day 14 completion: Files restored
- Day 21 completion: Phase 0 done

---

## 🎯 NEXT STEPS

**If Phase 0 is approved**:
1. Review PHASE_0_DAY1_CHECKLIST.md for tomorrow
2. Set up 3-4 hour block for Day 1 (GMP/MPFR setup)
3. Prepare development environment
4. Set calendar reminders for validation gates

**If modifications requested**:
1. List specific changes
2. Update this document
3. Re-evaluate timeline
4. Proceed when ready

**If deferred**:
1. Document decision
2. Plan restart date
3. Preserve all planning documents
4. Maintain document currency

---

**Questions?** All reference documentation is in the faster-blaster-reference root directory.  
**Ready to start?** Open PHASE_0_DAY1_CHECKLIST.md next.

