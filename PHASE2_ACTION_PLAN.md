# Phase 2 Action Plan - Complete BLAS Modernization

**Date**: January 15, 2026  
**Status**: Ready to Execute  
**Target**: 100/100 BLAS operations with C23 decorators

---

## What We're Doing

Converting the remaining **40 complex-precision BLAS operations** to C23.

Current state:
- Real-precision: 60/60 ✅
- Complex-precision: 0/40 ⏳

Goal: 100/100 ✅

---

## The 20 Operations to Update

### Level 2 (Matrix-Vector)
```
cgemv.c  - Complex single precision GEMV
zgemv.c  - Complex double precision GEMV
csymv.c  - Complex single precision SYMV
zsymv.c  - Complex double precision SYMV
chemv.c  - Complex Hermitian single precision
zhemv.c  - Complex Hermitian double precision
ctrmv.c  - Complex triangular single precision
ztrmv.c  - Complex triangular double precision
ctrsv.c  - Complex triangular solve single precision
ztrsv.c  - Complex triangular solve double precision
```

### Level 3 (Matrix-Matrix)
```
cgemm.c  - Complex single precision GEMM
zgemm.c  - Complex double precision GEMM
csymm.c  - Complex single precision SYMM
zsymm.c  - Complex double precision SYMM
chemm.c  - Complex Hermitian single precision
zhemm.c  - Complex Hermitian double precision
ctrmm.c  - Complex triangular single precision
ztrmm.c  - Complex triangular double precision
ctrsm.c  - Complex triangular solve single precision
ztrsm.c  - Complex triangular solve double precision
```

---

## How to Do It

### Step 1: Find the Files
```bash
cd c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src\blas
ls level2/
ls level3/
```

### Step 2: Check Current Format
Look at an existing complex operation file (e.g., `level1/dot/cdotc.c`):

```c
// Current format - check what we have
#include "blas_reference.h"

// Function declaration (usually wrapped)
...
```

### Step 3: Add the Decorator

**For Level 2**:
Find the function declaration and add decorator:
```c
BLAS_L2_KERNEL
void cgemv_(...) {
    // function body
}
```

**For Level 3**:
Find the function declaration and add decorator:
```c
BLAS_L3_KERNEL
void cgemm_(...) {
    // function body
}
```

### Step 4: Verify Includes
Ensure `blas_reference.h` is included (it provides the decorators):
```c
#include "blas_reference.h"
```

### Step 5: Compile
```powershell
cd build
cmake --build . --config Release 2>&1 | Select-String "error" | Select-Object -First 20
```

### Step 6: Report
- Count successes (should be 20)
- Report any errors
- Move to next phase if 0 errors

---

## Pattern to Follow

### Real-Precision Decorator (Already Done - Reference)
```c
// From src/blas/level2/gemv/dgemv.c (example)
#include "blas_reference.h"

BLAS_L2_KERNEL
void dgemv_(const char *trans, const int *m, const int *n,
            const double *alpha, const double *a, const int *lda,
            const double *x, const int *incx,
            const double *beta, double *y, const int *incy) {
    // ... function body ...
}
```

### Complex-Precision to Add (Same Pattern)
```c
// For src/blas/level2/gemv/cgemv.c (new)
#include "blas_reference.h"

BLAS_L2_KERNEL
void cgemv_(const char *trans, const int *m, const int *n,
            const float _Complex *alpha, const float _Complex *a, const int *lda,
            const float _Complex *x, const int *incx,
            const float _Complex *beta, float _Complex *y, const int *incy) {
    // ... function body (same as original) ...
}
```

**That's literally it.** Just add `BLAS_L2_KERNEL` or `BLAS_L3_KERNEL` before the function declaration.

---

## Quick Reference: Macro Definitions

From `include/blas_decorators.h`:

```c
#define BLAS_L2_KERNEL [[gnu::pure]] [[gnu::nothrow]]
#define BLAS_L3_KERNEL [[gnu::pure]] [[gnu::nothrow]]
```

These macros are already defined. You just need to use them.

---

## Verification Checklist

For each file you update:
- [ ] Find the function declaration
- [ ] Add `BLAS_L2_KERNEL` or `BLAS_L3_KERNEL`
- [ ] Keep everything else the same
- [ ] Compile and check for errors
- [ ] Move to next file

---

## Expected Compilation Time

- Per-file inspection: 1-2 minutes
- Per-file modification: 30 seconds
- Total modification time: 20 files × 2 min = ~40 minutes
- Compilation time: 2-5 minutes
- **Total Phase 2 duration: ~1 hour**

---

## After Phase 2 Complete

When all 40 complex operations are decorated and compile successfully:

1. **Phase 3**: Modernize LAPACK computational (824 operations)
2. **Phase 4**: Modernize LAPACK auxiliary (791 operations)
3. **Phase 5**: Final integrated benchmarking (entire 2,980 operation library)

---

## Success Criteria

Phase 2 is complete when:

✅ All 20 complex Level 2 files updated  
✅ All 20 complex Level 3 files updated  
✅ All 40 files compile with 0 errors  
✅ All decorators properly applied  
✅ Ready to move to LAPACK

---

## If You Get Stuck

### "Can't find the files"
→ They might be in nested directories under `level2/` and `level3/`

### "Compilation error after adding decorator"
→ Check that `blas_reference.h` is included at the top

### "Decorator not recognized"
→ Verify `include/blas_decorators.h` exists and has the macro definitions

### "Complex type issues"
→ The decorator goes on the function, not the type. Leave types as-is.

---

## Next: Phase 3

Once Phase 2 is complete, we'll apply the same strategy to LAPACK:

- 824 computational routines
- 791 auxiliary routines
- Same decorator approach
- Larger scope, same method

Then final integrated benchmarking of the complete modernized library.

---

**Ready to start?**

Go to: `src/blas/level2/gemv/` and find `cgemv.c`

Add `BLAS_L2_KERNEL` before the function declaration and test the pattern.

Let me know when you've updated a few files and I can help with the rest.

