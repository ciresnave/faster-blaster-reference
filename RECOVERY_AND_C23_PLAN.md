# Recovery and C23 Modernization Plan

**Date**: January 17, 2026  
**Status**: Recovery + C23 Enhancement Phase  
**Goal**: Restore 185 corrupted files + complete C23 modernization

---

## Current State Assessment

### What's Working ✅
- **606 LAPACK auxiliary files** - properly formatted with `LAPACK_AUX` decorator
- **824 LAPACK computational files** - decorated with `LAPACK_KERNEL`
- **~73 BLAS operations** - decorated with appropriate `BLAS_L*_KERNEL` macros
- **Backups exist** from January 15, 2026 (but some files were already empty)
- **Generation scripts available** - can regenerate operations from Python scripts

### What Needs Recovery ❌
- **185 LAPACK auxiliary files** - corrupted to 3-10 bytes (decorator only, no code)
- Files can be regenerated from Python generation scripts

### Files Status
```
Total auxiliary files: 791
├── Working files:     606 (76.6%)
├── Corrupted files:   185 (23.4%)
└── Backups:          Available but incomplete
```

---

## Recovery Strategy

### Phase 1: Regenerate Corrupted Auxiliary Files

#### Step 1.1: Identify All Corrupted Files
```powershell
$corrupted = Get-ChildItem src/lapack/auxiliary/*.c | Where-Object { $_.Length -lt 100 } | Select-Object -ExpandProperty Name
$corrupted | Out-File corrupted_files_list.txt
```

#### Step 1.2: Check Which Generation Scripts Have Them
Python generation scripts that contain auxiliary operations:
- `generate_critical_ops.py` - LACGV, LASET, LASCL operations (high-priority)
- `generate_lapack_aux.py` - Bulk auxiliary operations
- `generate_bulk_aux.py` - Additional auxiliary operations
- `generate_remaining_aux.py` - Remaining auxiliary operations
- `generate_final_aux.py` - Final batch of auxiliary operations
- `generate_additional_aux.py` - Additional auxiliary routines

#### Step 1.3: Create Unified Regeneration Script
Create `regenerate_corrupted_aux.py` that:
1. Reads `corrupted_files_list.txt`
2. Searches all generation scripts for those operations
3. Extracts the code templates
4. Regenerates files with proper structure
5. Applies `LAPACK_AUX` decorator
6. Formats with clang-format

---

## C23 Modernization Strategy

### Phase 2: Complete BLAS Decorations

**Status**: 73/80 operations decorated (7 missing)

#### Step 2.1: Find Undecorated BLAS Files
```powershell
Get-ChildItem src/blas/level*/*.c | ForEach-Object {
    $content = Get-Content $_.FullName -Raw
    if ($content -notmatch 'BLAS_L[123]_KERNEL') {
        $_.Name
    }
}
```

#### Step 2.2: Apply Decorators
- Level 1: `BLAS_L1_KERNEL [[gnu::nothrow]]`
- Level 2: `BLAS_L2_KERNEL [[gnu::nothrow]]`
- Level 3: `BLAS_L3_KERNEL [[gnu::nothrow]]`

### Phase 3: Enhanced C23 Features

Beyond `[[gnu::nothrow]]`, implement additional C23 features:

#### 3.1 Type-Generic Dispatch (Priority: High)
**File**: `include/blas_generic.h`

Add _Generic macros for precision dispatch:
```c
#define axpy(n, alpha, x, incx, y, incy) \
    _Generic((alpha), \
        float:           saxpy_, \
        double:          daxpy_, \
        float _Complex:  caxpy_, \
        double _Complex: zaxpy_ \
    )((n), &(alpha), (x), (incx), (y), (incy))
```

Benefits:
- Users can call `axpy()` instead of `saxpy_`/`daxpy_`/etc.
- Automatic precision selection at compile-time
- Zero runtime overhead

#### 3.2 Constexpr for Compile-Time Constants (Priority: Medium)
**Example**: Matrix size limits, safe minimums/maximums

```c
constexpr float FLT_SAFE_MIN = 1.1754944e-38f;
constexpr double DBL_SAFE_MIN = 2.2250738585072014e-308;
```

#### 3.3 Static Assertions for Parameter Validation (Priority: Medium)
**File**: `include/blas_safe.h`

```c
#define AXPY_CHECK(n, incx, incy) \
    _Static_assert((n) > 0, "AXPY: n must be positive"); \
    _Static_assert((incx) != 0, "AXPY: incx must be non-zero"); \
    _Static_assert((incy) != 0, "AXPY: incy must be non-zero")
```

#### 3.4 Likely/Unlikely Attributes (Priority: Low)
For hot paths and error handling:

```c
if (n <= 0 || incx <= 0) [[unlikely]] {
    return;
}

for (int i = 0; i < n; i++) [[likely]] {
    // hot loop body
}
```

#### 3.5 Alignment Attributes for Vectorization (Priority: Medium)
```c
void saxpy_(int *n, float *alpha, 
            float * restrict __attribute__((aligned(32))) x,
            int *incx,
            float * restrict __attribute__((aligned(32))) y, 
            int *incy);
```

---

## Implementation Order

### Week 1: Recovery (Priority: Critical)
**Days 1-2**:
1. ✅ Create `regenerate_corrupted_aux.py`
2. ✅ Regenerate all 185 corrupted files
3. ✅ Apply `LAPACK_AUX` decorator
4. ✅ Format with clang-format
5. ✅ Verify compilation

**Days 3-4**:
6. ✅ Find 7 missing BLAS decorations
7. ✅ Apply decorators
8. ✅ Verify all 80 BLAS operations decorated

**Day 5**:
9. ✅ Full compilation test
10. ✅ Run test suite on all operations
11. ✅ Update C23_MODERNIZATION_FINAL_REPORT.md

### Week 2: Enhanced C23 Features
**Days 1-2**: Type-generic dispatch system
- Create `include/blas_generic.h`
- Add _Generic macros for all BLAS L1 operations (44 ops)
- Test compilation and dispatch correctness

**Days 3-4**: Constexpr and static assertions
- Add constexpr constants to `include/blas_constants.h`
- Create `include/blas_safe.h` with static assertions
- Apply to critical operations

**Day 5**: Optimization attributes
- Add likely/unlikely to error paths
- Add alignment attributes to vectorizable operations
- Benchmark performance improvements

---

## Success Criteria

### Phase 1 Complete When:
- ✅ All 791 auxiliary files exist and compile
- ✅ All 80 BLAS operations have decorators
- ✅ All 824 computational operations validated
- ✅ Full test suite passes
- ✅ Documentation updated

### Phase 2 Complete When:
- ✅ Type-generic dispatch works for all BLAS L1 operations
- ✅ Constexpr constants defined
- ✅ Static assertions added to critical operations
- ✅ Performance benchmarks show no regression
- ✅ Code compiles with `-std=c23 -Wall -Wextra -Wpedantic`

---

## Tools & Scripts

### Existing Scripts
- `preprocess_and_format.ps1` - BLAS decorator application
- `preprocess_lapack.ps1` - LAPACK decorator application
- `fix_lapack_aux.ps1` - Auxiliary decorator correction
- `generate_*.py` - Various operation generators

### New Scripts Needed
1. `regenerate_corrupted_aux.py` - Restore 185 files
2. `find_undecorated_blas.ps1` - Locate missing decorators
3. `apply_generic_dispatch.py` - Add _Generic macros
4. `validate_c23_features.ps1` - Verify all C23 features applied

---

## Risk Mitigation

### Backup Strategy
Before any modifications:
```powershell
$timestamp = Get-Date -Format "yyyyMMdd_HHmmss"
Copy-Item -Recurse src/lapack/auxiliary "backups/auxiliary_pre_recovery_$timestamp"
Copy-Item -Recurse src/blas "backups/blas_pre_c23_enhancement_$timestamp"
```

### Testing Strategy
After each phase:
1. Full compilation test (Clang 18.1.8, C23 mode)
2. Run operation-specific tests
3. Compare output against known-good results
4. Performance regression check

---

## Next Actions

**Immediate** (Today):
1. Create `regenerate_corrupted_aux.py`
2. Run it to restore 185 files
3. Verify compilation

**Short-term** (This week):
1. Complete BLAS decorator application
2. Full test suite run
3. Update progress reports

**Medium-term** (Next week):
1. Implement type-generic dispatch
2. Add enhanced C23 features
3. Performance benchmarking

---

## Status Tracking

| Task                  | Status | Files   | Notes         |
| --------------------- | ------ | ------- | ------------- |
| BLAS decorations      | 91%    | 73/80   | 7 missing     |
| LAPACK computational  | 100%   | 824/824 | ✅ Complete    |
| LAPACK auxiliary      | 77%    | 606/791 | 185 corrupted |
| Type-generic dispatch | 0%     | 0/44    | Not started   |
| Enhanced C23 features | 0%     | 0       | Not started   |

**Overall Progress**: 1503/2040 operations = 73.7% complete

