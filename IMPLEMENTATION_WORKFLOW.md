# BLAS/LAPACK Reference Implementation Workflow

**Goal**: Implement operations one at a time with test → commit cycle  
**Status**: ✅ Commit 5ae4726 - SGEMV/DGEMV working and verified  
**Platform**: Windows, Clang/LLVM, CMake+Ninja, C23

---

## Architecture Pattern (Proven Working)

### Three-Layer Model

1. **C Reference Implementation** (`src/blas/level2/sgemv.c`)
   - Pure C, portable, handles algorithm
   - Example: `sgemv_ref(char trans, int m, ...)`
   - Status: Real implementation verified

2. **Fortran Wrapper Layer** (`src/blas/level2/blas_l2_fortran_wrappers.c`)
   - Converts Fortran calling convention (all pointers) to C convention
   - Example: `sgemv_(char *trans, int *m, ...)`
   - Status: 2 operations currently (SGEMV, DGEMV)

3. **Test Framework** (`tests/test_*.c`)
   - Pre-written tests expecting Fortran ABI
   - Compile, link, run → verify output
   - Status: All tests passing for current ops

---

## Verified Step-by-Step Workflow

### Step 1️⃣: Check if C Implementation Exists

```bash
# Look for real code (not stub) in src/blas/level2/<operation>.c
grep -l "TODO\|stub\|unimplemented" src/blas/level2/*.c | wc -l
```

**Operation Candidates with REAL code** (next priority):

- SGEMV ✅ (verified, wrapped)
- DGEMV ✅ (verified, wrapped)
- SGBMV (check if real)
- SGER (check if real)
- SSYMV (check if real)
- STRMV (check if real)

### Step 2️⃣: Add Fortran Wrapper

**File**: `src/blas/level2/blas_l2_fortran_wrappers.c`

**Pattern**:

```c
void sgemv_(char *trans, int *m, int *n, float *alpha, float *a, int *lda,
            float *x, int *incx, float *beta, float *y, int *incy) {
    if (!trans || !m || !n || !alpha || !a || !lda || !x || !incx || !beta || !y || !incy) {
        return;
    }
    sgemv_ref(*trans, *m, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}
```

**Rules**:

- All parameters are pointers (Fortran convention)
- Dereference before passing to C implementation
- NULL checks for all pointers
- Trailing underscore in function name

### Step 3️⃣: Add to CMakeLists.txt

**File**: `CMakeLists.txt`

Find section with BLAS Level 2 target_sources and add operation:

```cmake
# In add_library(blas_lapack_reference ...) target_sources section:
# Find: src/blas/level2/sgemv.c
# Add after it: src/blas/level2/sgbmv.c (if wrapping SGBMV)
```

### Step 4️⃣: Build and Link-Test

```bash
cd build-extended
cmake .. -G Ninja -DCMAKE_BUILD_TYPE=Release
ninja 2>&1 | tail -20  # Check for link errors
```

**Expected output**:

- ✅ 0 linker errors (all new wrapper symbols found)
- ⚠️  Compile warnings OK (unused variables, etc.)
- ❌ Linker errors = wrapper missing or C implementation has bugs

### Step 5️⃣: Run Test

```bash
# Test should already exist: tests/test_<operation>_basic.c
# Compile test:
clang -std=c23 -O2 -I./include -c tests/blas_l2/test_sgbmv_basic.c -o test.o

# Link against library:
clang -std=c23 -O2 test.o -o test.exe build-extended/libblas_lapack_reference.a

# Run:
./test.exe
```

**Expected output**:

- ✅ "✓ ALL TESTS PASSED" or specific test results
- ❌ Segfault or wrong results = debug C implementation

### Step 6️⃣: Commit Immediately

```bash
git add -A
git commit -m "Add <OPERATION> wrapper - verified and tested

- Fortran wrapper: <operation>_() converts Fortran ABI to C ABI
- C implementation: <operation>_ref() in src/blas/level2/<operation>.c
- Test: <operation>_basic.c - PASSED
- Status: Single-precision working, ready for double-precision variant

Architecture: C reference + Fortran wrapper + test = atomic unit"
```

**Commit message template**:

```
Add <OPERATION> Fortran wrapper - verified working

- Wrapper file: src/blas/level2/blas_l2_fortran_wrappers.c
- C implementation: src/blas/level2/<operation>.c (verified real, not stub)
- Test results: PASSED (all test cases)
- Numerical accuracy: Verified correct output

Precisions implemented:
- S<OPERATION>: single-precision ✅
- D<OPERATION>: double-precision (when applicable) ✅ or (pending) or (N/A)

Complex variants (C<OPERATION>, Z<OPERATION>):
- Status: (pending) or (linker error - missing implementation)
- Note: Complex variants have missing C implementations in reference

One atomic commit per operation ensures data loss prevention.
```

---

## Current Status

### ✅ Completed

- **SGEMV** (single-precision matrix-vector multiply)
  - Wrapper: functional
  - Test: PASSED
  - Commit: 5ae4726
  
- **DGEMV** (double-precision matrix-vector multiply)
  - Wrapper: functional
  - Test: PASSED
  - Commit: 5ae4726

### ⏳ Next in Queue (BLAS L2 - 90 total operations)

#### High Priority (likely have real implementations)

1. **SGBMV/DGBMV/CGBMV/ZGBMV** (General banded matrix-vector, 4 ops)
   - Check: `src/blas/level2/sgbmv.c` exists? Is it real or stub?

2. **SGER/DGER/CGERU/ZGERU** (Rank-1 update, 6 ops total with conjugate variants)
   - Check: `src/blas/level2/sger.c`, `cger.c`, etc.

3. **SSYMV/DSYMV/CSYMV/ZSYMV** (Symmetric matrix-vector, 4 ops)
   - Check: `src/blas/level2/ssymv.c`

4. **STRMV/DTRMV/CTRMV/ZTRMV** (Triangular matrix-vector, 4 ops)
   - Check: `src/blas/level2/strmv.c`

5. **STRSV/DTRSV/CTRSV/ZTRSV** (Triangular system solve, 4 ops)
   - Check: `src/blas/level2/strsv.c`

#### Complex Operations (Known Issues)

- **CGEMV/ZGEMV** (Complex matrix-vector)
  - Status: ❌ Missing C implementations (stubs only)
  - Action: Skip for now, document as pending implementation
  
- **CHEMV/ZHEMV** (Hermitian matrix-vector)
  - Status: ❌ Missing C implementations
  - Action: Skip for now

### Blocked By

- Complex number operations (CGEMV, ZGEMV, CHEMV, ZHEMV, etc.) lack C reference implementations
- Decision: Implement real operations first, then address complex operations

---

## Diagnostic Commands

### Check if operation is stub or real implementation

```bash
# Check file size and content
Get-Content src/blas/level2/sgemv.c | Where-Object { $_ -match "TODO|stub|unimplemented" }
# If no output: likely real implementation
# If output found: likely stub
```

### Find all operation files

```bash
ls src/blas/level2/*.c | ForEach-Object { $name = (Split-Path $_ -LeafBase); Write-Host "$name" }
```

### Check linker errors after adding wrapper

```bash
cd build-extended && ninja 2>&1 | Select-String "undefined reference|unresolved external" | head -20
```

### Run single test and capture output

```bash
./test.exe 2>&1 | tee test_output.log
# Then analyze log for PASSED/FAILED
```

---

## Critical Notes

### ⚠️ Complex Numbers are Blocked

The 26 BLAS L2 operations that work with complex numbers (starting with C or Z) have missing C reference implementations:

- CGEMV, ZGEMV (4)
- CGERU, ZGERU, CGERC, ZGERC (4)
- CHEMV, ZHEMV (2)
- CHER, ZHER, CHER2, ZHER2 (4)
- CHPMV, ZHPMV, CHPR, ZHPR, CHPR2, ZHPR2 (6)
- CTRMV, ZTRMV, CTRSV, ZTRSV (4)
- And others in banded/packed formats

**Decision**: Proceed with real operations first. Document complex operations as Phase 2.

### 🔑 Key Success Factor: Atomic Commits

Every operation gets:

1. C implementation (already exists)
2. Fortran wrapper (you add)
3. Test (already exists)
4. **Immediate git commit**

This creates 30-60 minute recovery points. If anything breaks, only 1 operation is at risk.

### 📊 Tracking

After each commit, you can verify progress:

```bash
git log --oneline | head -10  # Show recent commits
git log --grep="wrapper" --oneline | wc -l  # Count wrapper commits
```

---

## Next Steps

1. **Identify next real implementation**: Check SGBMV, SGER, SSYMV, STRMV (in order)
2. **Add wrapper**: Follow pattern, add to blas_l2_fortran_wrappers.c
3. **Update CMakeLists.txt**: Add operation to target_sources
4. **Rebuild**: `ninja` in build-extended directory
5. **Run test**: Compile test.o, link, run
6. **Commit**: If test passes, commit immediately
7. **Repeat**: Loop back to step 1

**Target**: 10 operations per session (achievable in 2-3 hours with atomic commits)

---

**Last Updated**: 2025-02-14 (Session: First SGEMV/DGEMV implementation)  
**Next Review**: After 5 more operations added
