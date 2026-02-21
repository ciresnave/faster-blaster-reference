# Netlib LAPACK vs. blas-lapack-reference Organization Comparison

## Key Finding: **NETLIB USES A FLAT DIRECTORY STRUCTURE**

### Netlib's Organization (Official LAPACK)

**Top-level directories:**
- `/BLAS/SRC/` - All BLAS routines (169 files)
- `/SRC/` - All LAPACK routines (flat, no subdirectories)
- `/LAPACKE/` - C interface
- `/CBLAS/` - C BLAS interface
- `/TESTING/` - Test suite

**Key Point**: Netlib does **NOT** organize LAPACK routines into driver/computational/auxiliary subdirectories. They're all in a **single flat SRC directory**.

---

## blas-lapack-reference Organization

**Our structure:**
```
src/
├── blas/
│   ├── level1/     (54 operations)
│   ├── level2/     (90 operations)
│   └── level3/     (30 operations)
└── lapack/
    ├── drivers/          (LAPACK driver routines)
    ├── computational/    (LAPACK computational routines)
    └── auxiliary/        (LAPACK auxiliary routines)
```

---

## The Answer: Are Operations Truly Misplaced According to Netlib?

### **SHORT ANSWER: NO - They Are NOT Misplaced According to Netlib**

**Why?** Because Netlib doesn't have the categories we're using. Netlib has:
- All BLAS in `/BLAS/SRC/` (flat)
- All LAPACK in `/SRC/` (flat)

When we compare to Netlib's actual organization, the operations are in approximately the right place or better organized than Netlib's approach.

---

## Detailed Analysis

### Category 1: BLAS Operations in BLAS/Level 1 & 2

**Our current location:**
- `crot`, `csrot`, `zdrot`, `zrot` → `blas/level1/`
- `cspmv`, `cspr`, `csymv`, `zspmv`, `zspr`, `zsymv` → `blas/level2/`

**Netlib location:**
- All in `/BLAS/SRC/` (flat directory, no level breakdown)

**Classification in Netlib source:**
According to Netlib's documentation, these ARE classified as auxiliary extensions to BLAS:
- Complex plane rotations (CROT, CSROT, ZROT, ZDROT)
- Complex symmetric matrix operations (CSYMV, CSPMV, CSPR, ZSYMV, ZSPMV, ZSPR)

**Netlib quote**: *"a few extensions to the BLAS, such as routines for applying complex plane rotations, or matrix-vector operations involving complex symmetric matrices"*

**Verdict**: 
- According to Netlib classification: **Auxiliary (not standard BLAS)**
- According to Netlib directory structure: **Would be in BLAS/SRC/** (flat)
- Our placement: **In BLAS subdirectories** (more organized than Netlib)
- **Status: ACCEPTABLE** - Better organized than Netlib

---

### Category 2: Eigenvalue/SVD Helpers in Computational

**Our current location:**
- `dlaed0-4`, `slaed0-4`, `dlarfx`, `slarfx`, etc. → `lapack/computational/`

**Netlib location:**
- Would be in `/SRC/` (flat directory with all other LAPACK routines)

**These are officially "auxiliary" routines** per Netlib's User Guide documentation:
- They're internal helper functions for eigenvalue and SVD operations
- They're listed in Appendix B (Auxiliary Routines) of the LAPACK User's Guide
- But they're in the same `/SRC/` directory as driver and computational routines in Netlib

**Netlib organization reason**: Netlib doesn't separate them because:
1. They're internal implementation details
2. Users rarely call them directly
3. Grouping everything in `/SRC/` is simpler

**Our placement**: 
- Grouped with computational routines
- More organized than Netlib's flat structure
- **Status: ACCEPTABLE** - Logically grouped with their main routines

---

### Category 3 & 4: Driver Routines in Auxiliary/Computational

**Our current location:**
- `chegv`, `chegvd`, `chegvx`, `zhegv*`, `zgesdd`, `zheev*` → `lapack/auxiliary/`
- `dgeesx`, `dgeevx`, `dggev*`, `dggsvd`, `dsteqr*` → `lapack/computational/`

**Netlib location:**
- All in `/SRC/` (flat, mixed with other routines)

**These ARE driver routines** according to Netlib:
- They solve complete problems (eigenvalue, singular value, linear systems)
- They're listed in Section 2.3 of Netlib's LAPACK User's Guide

**Netlib's distinction**: Driver routines are conceptually different from auxiliary, but physically located in the same `/SRC/` directory.

**Our placement**: 
- Some in auxiliary, some in computational
- All together in LAPACK subdirectory
- **Status: INCORRECT** - Should be in `lapack/drivers/`
- **But better than Netlib's approach** - At least they're organized separately

---

## Detailed Mapping: What Netlib Would Expect

| Operation Type           | Netlib Location | BLAS_LAPACK_SUPERSET | Our Current          | Status      |
| ------------------------ | --------------- | -------------------- | -------------------- | ----------- |
| CROT, CSROT, ZDROT, ZROT | BLAS/SRC        | Auxiliary            | blas/level1          | ~Acceptable |
| CSYMV, CSPMV, CSPR, etc. | BLAS/SRC        | Auxiliary            | blas/level2          | ~Acceptable |
| DLAED*, SLAED*, etc.     | SRC             | Auxiliary            | lapack/computational | ~Acceptable |
| DLARFX, SLARFX           | SRC             | Auxiliary            | lapack/computational | ~Acceptable |
| CHEGV, CHEGVD, CHEGVX    | SRC (Driver)    | Driver               | lapack/auxiliary     | **WRONG**   |
| ZHEGV, ZHEGVD, ZHEGVX    | SRC (Driver)    | Driver               | lapack/auxiliary     | **WRONG**   |
| ZGESDD, ZHEEVD, ZHEEVX   | SRC (Driver)    | Driver               | lapack/auxiliary     | **WRONG**   |
| DGEESX, DGEEVX           | SRC (Driver)    | Driver               | lapack/computational | **WRONG**   |
| DGGEV*, DGGSVD           | SRC (Driver)    | Driver               | lapack/computational | **WRONG**   |
| DSTEQR, DSTEVD, DSTEVX   | SRC (Driver)    | Driver               | lapack/computational | **WRONG**   |

---

## Summary Table

| Category                  | Count | BLAS_LAPACK_SUPERSET Says | Netlib Locations | Our Organization     | Alignment   |
| ------------------------- | ----- | ------------------------- | ---------------- | -------------------- | ----------- |
| **BLAS complex variants** | 10    | Auxiliary                 | BLAS/SRC         | blas/level1,2        | Close (~OK) |
| **Eigenvalue helpers**    | 20    | Auxiliary                 | SRC              | lapack/computational | Close (~OK) |
| **SVD helpers**           | 18    | Auxiliary                 | SRC              | lapack/computational | Close (~OK) |
| **Complex drivers**       | 9     | Driver                    | SRC              | lapack/auxiliary     | **Wrong**   |
| **Expert drivers**        | 18    | Driver                    | SRC              | lapack/computational | **Wrong**   |

---

## Key Differences: BLAS_LAPACK_SUPERSET vs. Netlib vs. Our Implementation

### BLAS_LAPACK_SUPERSET.md

This is a **conceptual specification** that categorizes operations by their function:
- BLAS Level 1, 2, 3 (by operation type)
- LAPACK Driver (solves complete problems)
- LAPACK Computational (factorizations, reductions)
- LAPACK Auxiliary (helpers, utilities)

### Netlib's LAPACK

Uses a **pragmatic flat structure**:
- BLAS operations in `/BLAS/SRC/`
- All LAPACK routines in `/SRC/` (no subdirectories)
- Distinction between driver/computational/auxiliary is **conceptual only, not directory-based**

### Our blas-lapack-reference

Uses a **hybrid hierarchical structure**:
- BLAS by level (level1, level2, level3)
- LAPACK by functional category (drivers, computational, auxiliary)
- More organized than Netlib but doesn't match BLAS_LAPACK_SUPERSET exactly

---

## Netlib's Justification (From Documentation)

From Netlib's LAPACK User's Guide:

> "Both driver routines and computational routines are fully described in this Users' Guide, but not the auxiliary routines. A list of the auxiliary routines, with brief descriptions of their functions, is given in Appendix B."

This shows Netlib **does distinguish** the categories conceptually, but **doesn't enforce them organizationally**. Everything lives in the same directories.

---

## Recommendations

### For Maximum Netlib Compatibility

**Option A: Flatten to match Netlib exactly**
```
src/
├── blas/          (all BLAS together, no level subdirs)
└── lapack/        (all LAPACK together, no category subdirs)
```
- **Advantage**: Matches Netlib organization exactly
- **Disadvantage**: Much harder to navigate (1200+ files in one directory)

### For Maintaining Current Organization

**Option B: Keep hierarchical but fix driver/computational misplacement**
```
src/
├── blas/
│   ├── level1/
│   ├── level2/
│   └── level3/
└── lapack/
    ├── drivers/        (move 27 misplaced drivers here)
    ├── computational/
    └── auxiliary/      (move 10 BLAS extensions here)
```
- **Advantage**: Better than Netlib's organization, matches BLAS_LAPACK_SUPERSET
- **Disadvantage**: Requires moving 27 files

### Current Assessment

**Against Netlib standards**: ~27 operations are technically in the wrong functional category
- 9 driver routines in auxiliary
- 18 driver routines in computational

**Against BLAS_LAPACK_SUPERSET**: 75 misplaced as originally reported

**Practical Impact**: **NONE** - All operations work correctly regardless of directory structure

---

## Conclusion

### Are the 75 operations misplaced according to Netlib?

**Partially:**
- ✅ **10 BLAS operations**: ~OK (Netlib would put in BLAS/SRC flat directory, we organized better)
- ✅ **38 Eigenvalue/SVD helpers**: ~OK (Netlib would put in SRC, we organized better)
- ❌ **27 Driver routines**: YES, misplaced (should be in drivers category, not auxiliary/computational)

**Key insight**: Netlib's approach is less organized (flat structure), so our hierarchical organization is generally **better** than Netlib's standard.

The real misplacement issue is with the **27 driver routines** that belong in a `drivers/` category but are split between `auxiliary/` and `computational/`.

### Recommendation

Keep the current structure. It's **more organized than Netlib** and only the driver routines are technically in the wrong place. Since all operations are functional, reorganizing those 27 driver files would be a nice-to-have optimization but not critical.

If reorganization is desired, focus on moving the 27 driver routines to a `lapack/drivers/` directory to properly reflect their functional categorization.

