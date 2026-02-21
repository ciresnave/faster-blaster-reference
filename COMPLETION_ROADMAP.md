# LAPACK Driver Implementation Completion Roadmap

## Executive Summary

**Goal**: Implement all 246 LAPACK driver operations from BLAS_LAPACK_SUPERSET.md

**Current Status** (After current session):
- **Total Files**: ~218 / 246 (89%)
- **Functional**: ~101 / 246 (41%)
- **Stubs**: ~117 / 246 (48%)
- **Missing**: ~28 / 246 (11%)

---

## Phase 1: Complete Missing Files (~28 files)

### Hermitian Eigenvalue Variants (6 files) - HIGH PRIORITY
Based on SYEV pattern but for Hermitian matrices:

```c
// cheevx.c, zheevx.c - Hermitian selected eigenvalue
void cheevx_(char *jobz, char *range, char *uplo, int *n, float _Complex *a, int *lda,
             float *vl, float *vu, int *il, int *iu, float *abstol, int *m,
             float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork,
             float *rwork, int *iwork, int *ifail, int *info) {
    // Calls: CHETRD → CUNMTR → STEIN → CUNMTR for selected eigenvalues
}

// cheevd.c, zheevd.c - Hermitian divide-and-conquer
void cheevd_(char *jobz, char *uplo, int *n, float _Complex *a, int *lda,
             float *w, float _Complex *work, int *lwork, float *rwork, int *lrwork,
             int *iwork, int *liwork, int *info) {
    // Calls: CHETRD → CUNMTR → STEDC (divide-and-conquer)
}

// cheevr.c, zheevr.c - Hermitian RRR algorithm
void cheevr_(char *jobz, char *range, char *uplo, int *n, float _Complex *a, int *lda,
             float *vl, float *vu, int *il, int *iu, float *abstol, int *m,
             float *w, float _Complex *z, int *ldz, int *isuppz, float _Complex *work,
             int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info) {
    // Calls: CHETRD → CSTEMR (RRR algorithm) → CUNMTR
}
```

### Generalized Symmetric Eigenvalue (24 files) - CORE FUNCTIONALITY

#### SYGV family (8 files): ssygv.c, dsygv.c, ssygvx.c, dsygvx.c, ssygvd.c, dsygvd.c
```c
// Basic: SYGV (4 files) - Ax = λBx where B is positive definite
void ssygv_(int *itype, char *jobz, char *uplo, int *n, float *a, int *lda,
            float *b, int *ldb, float *w, float *work, int *lwork, int *info) {
    // itype: 1 (Ax=λBx), 2 (ABx=λx), 3 (BAx=λx)
    // Calls: SPOTRF(B) → SSYGST(reduce to standard form) → SSYEV
}

// Selected: SYGVX (2 files)
void ssygvx_(int *itype, char *jobz, char *range, char *uplo, int *n, float *a, int *lda,
             float *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, float *w, float *z, int *ldz, float *work, int *lwork,
             int *iwork, int *ifail, int *info) {
    // Calls: SPOTRF → SSYGST → SSYEVX
}

// Divide-and-conquer: SYGVD (2 files)
void ssygvd_(int *itype, char *jobz, char *uplo, int *n, float *a, int *lda,
             float *b, int *ldb, float *w, float *work, int *lwork,
             int *iwork, int *liwork, int *info) {
    // Calls: SPOTRF → SSYGST → SSYEVD
}
```

#### HEGV family (8 files): chegv.c, zhegv.c, chegvx.c, zhegvx.c, chegvd.c, zhegvd.c
Same pattern as SYGV but for Hermitian matrices:
- CHEGV: calls CPOTRF → CHEGST → CHEEV
- CHEGVX: calls CPOTRF → CHEGST → CHEEVX
- CHEGVD: calls CPOTRF → CHEGST → CHEEVD

#### SPGV family (4 files): sspgv.c, dspgv.c, sspgvx.c, dspgvx.c
Packed storage version of SYGV:
- SPGV: calls SPPTRF → SSPGST → SSPEV
- SPGVX: calls SPPTRF → SSPGST → SSPEVX

#### HPGV family (4 files): chpgv.c, zhpgv.c, chpgvx.c, zhpgvx.c
Packed Hermitian version:
- HPGV: calls CPPTRF → CHPGST → CHPEV
- HPGVX: calls CPPTRF → CHPGST → CHPEVX

---

## Phase 2: Convert Stubs to Functional (~117 files)

### Priority Conversion Order

#### 1. Symmetric/Hermitian System Solvers (~20 files)
**Status**: Most have stubs with parameter validation only

- **SYSV family** (sysv.c, dsysv.c, csysv.c, zsysv.c):
  ```c
  void ssysv_(char *uplo, int *n, int *nrhs, float *a, int *lda, int *ipiv,
              float *b, int *ldb, float *work, int *lwork, int *info) {
      // Convert stub → call SSYTRF then SSYTRS
      ssytrf_(uplo, n, a, lda, ipiv, work, lwork, info);
      if (*info == 0) {
          ssytrs_(uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
      }
  }
  ```

- **SYSVX family** (expert versions with equilibration/error bounds)
- **HESV/HESVX families** (Hermitian versions)
- **SPSV/HPSV families** (packed storage versions)

#### 2. Least Squares Solvers (~12 files)
**Status**: GELS variants mostly stubs

- **GELS family** (sgels.c, dgels.c, cgels.c, zgels.c):
  ```c
  void sgels_(char *trans, int *m, int *n, int *nrhs, float *a, int *lda,
              float *b, int *ldb, float *work, int *lwork, int *info) {
      // Overdetermined (m >= n): call SGEQRF → SORMQR → STRTRS
      // Underdetermined (m < n): call SGELQF → SORMLQ → STRTRS
  }
  ```

- **GELSY** (rank-revealing QR with column pivoting):
  ```c
  void sgelsy_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb,
               int *jpvt, float *rcond, int *rank, float *work, int *lwork, int *info) {
      // Calls: SGEQP3 (QR with pivoting) → SORMQR → STRSM
  }
  ```

- **GELSS** (SVD-based solution):
  ```c
  void sgelss_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb,
               float *s, float *rcond, int *rank, float *work, int *lwork, int *info) {
      // Calls: SGEBD2 → SBDSQR (SVD-based)
  }
  ```

- **GELSD** (divide-and-conquer SVD):
  ```c
  void sgelsd_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb,
               float *s, float *rcond, int *rank, float *work, int *lwork,
               int *iwork, int *info) {
      // Calls: SGEBD2 → SBDSDC (divide-and-conquer SVD)
  }
  ```

#### 3. Generalized Linear Least Squares (~8 files)

- **GGLSE** (Linear equality-constrained LS):
  ```c
  void sgglse_(int *m, int *n, int *p, float *a, int *lda, float *b, int *ldb,
               float *c, float *d, float *x, float *work, int *lwork, int *info) {
      // Solves: min ||c - Ax||₂ subject to Bx = d
      // Calls: SGGRQF → SORMRQ → STRTRS
  }
  ```

- **GGGLM** (Gauss-Markov linear model):
  ```c
  void sggglm_(int *n, int *m, int *p, float *a, int *lda, float *b, int *ldb,
               float *d, float *x, float *y, float *work, int *lwork, int *info) {
      // Solves: min ||y||₂ subject to d = Ax + By
      // Calls: SGGQRF → SORMQR → STRTRS
  }
  ```

#### 4. Packed/Banded Solvers (~15 files)

- **PPSV/PPSVX** (packed positive definite): Convert to call PPTRF → PPTRS
- **PBSV/PBSVX** (banded positive definite): Convert to call PBTRF → PBTRS
- **PTSV/PTSVX** (tridiagonal positive definite): Convert to call PTTRF → PTTRS
- **SPSV/SPSVX** (packed symmetric indefinite): Convert to call SPTRF → SPTRS
- **HPSV/HPSVX** (packed Hermitian indefinite): Convert to call HPTRF → HPTRS

#### 5. Generalized Non-Symmetric Eigenvalue (~15 files)

- **GGES family** (generalized Schur):
  ```c
  void sgges_(char *jobvsl, char *jobvsr, char *sort, void *selctg, int *n,
              float *a, int *lda, float *b, int *ldb, int *sdim, float *alphar,
              float *alphai, float *beta, float *vsl, int *ldvsl, float *vsr,
              int *ldvsr, float *work, int *lwork, int *bwork, int *info) {
      // Calls: SGGBAL → SGGHRD → SHGEQZ → STGEVC
  }
  ```

- **GGEV family** (generalized eigenvalues):
  ```c
  void sggev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *b, int *ldb,
              float *alphar, float *alphai, float *beta, float *vl, int *ldvl,
              float *vr, int *ldvr, float *work, int *lwork, int *info) {
      // Calls: SGGBAL → SGGHRD → SHGEQZ → STGEVC
  }
  ```

#### 6. Eigenvalue Variants with Stubs (~20 files)

Many *EVX, *EVD, *EVR variants currently have stubs. Pattern:
- **Standard**: Reduce → Compute → Backtransform
- **Selected (X)**: Add STEBZ/STEIN for selected eigenvalues
- **D&C (D)**: Use STEDC instead of STEQR
- **RRR (R)**: Use STEMR (Relatively Robust Representations)

---

## Implementation Strategy

### A. Batch Conversion Approach

**Step 1**: Create conversion templates for each family
```python
# Example: SYSV family template
SYSV_CONVERSION = {
    'old_pattern': r'\*info = -999;',
    'new_code_template': '''
    /* Factorize */
    {prefix}sytrf_(uplo, n, a, lda, ipiv, work, lwork, info);
    
    /* Solve */
    if (*info == 0) {{
        {prefix}sytrs_(uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
    }}
    '''
}
```

**Step 2**: Automated stub detection and replacement
```python
def convert_stub_to_functional(filename, template):
    """Replace stub code with functional implementation."""
    with open(filename, 'r') as f:
        content = f.read()
    
    if '*info = -999' in content:
        # Extract function signature and parameters
        # Apply template transformation
        # Replace stub section with functional code
        pass
```

### B. Testing Strategy

1. **Compilation Test**: Ensure all 246 files compile
   ```powershell
   cd src\lapack\drivers
   foreach ($file in Get-ChildItem *.c) {
       gcc -c -std=c99 -I../../../include $file.Name
       if ($LASTEXITCODE -ne 0) {
           Write-Output "ERROR: $($file.Name)"
       }
   }
   ```

2. **Stub Detection**: Verify no stubs remain
   ```powershell
   $stubs = Select-String -Path *.c -Pattern "\*info = -999"
   if ($stubs.Count -gt 0) {
       Write-Output "WARNING: Found $($stubs.Count) remaining stubs"
   }
   ```

3. **API Completeness**: Check against specification
   ```python
   # Compare BLAS_LAPACK_SUPERSET.md list against actual files
   spec_drivers = parse_spec_file()
   actual_files = glob.glob("*.c")
   missing = spec_drivers - actual_files
   ```

### C. Documentation

For each implemented driver, document:
- **Input parameters**: Descriptions and constraints
- **Computational routine calls**: Sequence and purpose
- **Workspace requirements**: Optimal lwork calculation
- **Error codes**: Parameter errors and computational failures

---

## Computational Routine Dependencies Map

### Factorizations
| Driver Type | Factorization | Solver | Purpose                 |
| ----------- | ------------- | ------ | ----------------------- |
| GESV        | GETRF         | GETRS  | LU factorization        |
| POSV        | POTRF         | POTRS  | Cholesky factorization  |
| SYSV        | SYTRF         | SYTRS  | Bunch-Kaufman symmetric |
| HESV        | HETRF         | HETRS  | Bunch-Kaufman Hermitian |
| GBSV        | GBTRF         | GBTRS  | Banded LU               |
| PBSV        | PBTRF         | PBTRS  | Banded Cholesky         |
| PTSV        | PTTRF         | PTTRS  | Tridiagonal Cholesky    |

### Reductions
| Purpose              | Real        | Complex     | Output           |
| -------------------- | ----------- | ----------- | ---------------- |
| Symmetric eigenvalue | SYTRD       | HETRD       | Tridiagonal      |
| General eigenvalue   | GEHRD       | GEHRD       | Hessenberg       |
| Bidiagonal (SVD)     | GEBD2/GEBRD | GEBD2/GEBRD | Bidiagonal       |
| QR factorization     | GEQRF       | GEQRF       | Upper triangular |
| LQ factorization     | GELQF       | GELQF       | Lower triangular |

### Orthogonal/Unitary Transformations
| Real  | Complex | Purpose                 |
| ----- | ------- | ----------------------- |
| ORGTR | UNGTR   | Generate Q from SYTRD   |
| ORGHR | UNGHR   | Generate Q from GEHRD   |
| ORGBR | UNGBR   | Generate Q/P from GEBRD |
| ORMQR | UNMQR   | Apply Q from GEQRF      |
| ORMLQ | UNMLQ   | Apply Q from GELQF      |

### Eigenvalue Solvers
| Routine | Matrix Type                 | Algorithm                   |
| ------- | --------------------------- | --------------------------- |
| STEQR   | Tridiagonal symmetric       | QR iteration                |
| STERF   | Tridiagonal symmetric       | Eigenvalues only            |
| STEDC   | Tridiagonal symmetric       | Divide-and-conquer          |
| STEMR   | Tridiagonal symmetric       | RRR algorithm               |
| STEBZ   | Tridiagonal symmetric       | Bisection (selected)        |
| STEIN   | Tridiagonal symmetric       | Inverse iteration (vectors) |
| HSEQR   | Hessenberg                  | Schur factorization         |
| TREVC   | Triangular/quasi-triangular | Eigenvectors                |

---

## Verification Checklist

### File Completeness
- [ ] All 246 drivers from BLAS_LAPACK_SUPERSET.md present
- [ ] No duplicate implementations
- [ ] Consistent naming convention (lowercase + underscore)

### Implementation Quality
- [ ] No files contain `*info = -999` stub indicator
- [ ] All drivers call appropriate computational routines
- [ ] Parameter validation matches LAPACK specification
- [ ] Workspace query handling (lwork = -1) implemented
- [ ] Error codes properly returned

### Code Standards
- [ ] C99 compliance (complex types via `_Complex`)
- [ ] Fortran-style interfaces with underscore suffix
- [ ] Proper include directives (`#include <complex.h>` for C/Z routines)
- [ ] Consistent indentation and formatting

### Compilation
- [ ] All files compile without errors
- [ ] All files compile without warnings (with -Wall -Wextra)
- [ ] No undefined references to computational routines

---

## Timeline Estimate

Based on ~145 remaining implementations (28 missing + 117 stubs):

**Phase 1 - Missing Files** (28 files): 6-8 hours
- Hermitian variants: 2 hours (6 files)
- Generalized eigenvalue: 4-6 hours (24 files)

**Phase 2 - Stub Conversions** (117 files): 20-30 hours
- Simple conversions (SYSV, POSV families): 5-8 hours (~40 files)
- Least squares (GELS variants): 4-6 hours (~12 files)
- GLM/GQR: 3-4 hours (~8 files)
- Generalized eigenvalue: 5-8 hours (~15 files)
- Complex variants: 3-5 hours (~42 files)

**Phase 3 - Testing & Documentation**: 8-12 hours
- Compilation testing: 2-3 hours
- Stub detection: 1 hour
- API verification: 2-3 hours
- Documentation: 3-5 hours

**Total Estimate**: 34-50 hours of focused implementation work

---

## Next Actions

### Immediate (Next Session)
1. ✅ Run `generate_all_remaining_drivers.py` to create PPSVX, PBSVX, PTSVX, STEV families
2. Create Hermitian eigenvalue variants (HEEVX, HEEVD, HEEVR - 6 files)
3. Start generalized eigenvalue families (SYGV, HEGV - 8 files)

### Short-Term (This Week)
1. Complete all 28 missing driver files
2. Begin stub conversions with simple families (SYSV, POSV)
3. Implement least squares solvers (GELS variants)

### Medium-Term (Next Week)
1. Complete all stub conversions
2. Full compilation testing
3. Document implementation status

### Long-Term (Following Weeks)
1. Integration testing with computational routines
2. Performance benchmarking
3. User documentation

---

## Success Criteria

✅ **Complete**: When ALL of the following are true:
1. Exactly 246 driver files present in `src/lapack/drivers/`
2. Zero files contain `*info = -999` stub indicator
3. All files compile without errors
4. Each driver calls appropriate computational routines
5. All drivers handle workspace queries correctly
6. Parameter validation matches LAPACK specification

---

## Notes

- Focus on correctness over performance initially
- Computational routines are assumed to exist (from reference LAPACK or BLIS)
- Workspace calculations can be simplified initially (use max estimates)
- Expert drivers (*X suffix) require condition number and error bound computations
- Generalized problems reduce to standard form then solve

**Priority**: Get all files functional first, optimize later

