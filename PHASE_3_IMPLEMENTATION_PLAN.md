# Phase 3 Implementation Plan: LAPACK Operations

**Date**: February 19, 2026  
**Status**: ✅ **READY TO BEGIN**  
**Objective**: Implement and test core LAPACK operations building on completed BLAS foundation

---

## Executive Summary

Phase 3 will focus on implementing and validating a strategic subset of LAPACK operations (~250-300 operations) that represent the highest value for scientific computing:

1. **Core Auxiliary Functions** (70 operations) - Fundamental utilities used by all LAPACK routines
2. **Factorization Operations** (80 operations) - LU, QR, Cholesky, SVD preprocessing
3. **Eigenvalue/Singular Value** (60 operations) - HEEV, SYEV, GEEV, GESVD
4. **Factorization Drivers** (40 operations) - High-level solvers and refinement

**Total Phase 3 Scope**: ~250 operations with comprehensive testing

---

## Phase 3 Strategic Approach

### Principle: Depth Before Breadth

Rather than implementing all 840+ LAPACK stubs, focus on:

- **Correctness**: Reference-quality implementations with extensive testing
- **Completeness**: All precision variants (S/D/C/Z) for each operation
- **Integration**: Verify interoperability with BLAS operations
- **Documentation**: Clear implementation guides for future contributors

### Success Metrics

| Metric | Target | Timeline |
|--------|--------|----------|
| Core Auxiliary Operations | 70/70 ✅ | Week 1-2 |
| Factorizations (LU/QR) | 20/20 ✅ | Week 2-3 |
| Eigenvalue Solvers | 30/30 ✅ | Week 3-4 |
| Test Coverage | 100% pass | Per operation |
| Build Status | Clean | Continuous |

---

## Priority 1: Core LAPACK Auxiliary Functions (70 operations)

### 1a: Matrix Norms & Condition Estimation (16 operations)

**Rationale**: Required by almost all LAPACK operations for equilibration, scaling, and error estimation

**Operations to Implement**:

```
Norms (16 operations):
  - SLANGE, DLANGE, CLANGE, ZLANGE (general matrix norm)
  - SLANSY, DLANSY, CLANSY, ZLANSY (symmetric/Hermitian norm)
  - SLANTR, DLANTR, CLANTR, ZLANTR (triangular norm)
  - SLACN2, DLACN2, CLACN2, ZLACN2 (condition number estimation)
```

**Implementation Pattern**:

```c
// Example: SLANGE (real single-precision general matrix norm)
float slange_ref(char norm, int m, int n, const float *A, int lda) {
    // Compute requested norm:
    // 'M' (max), 'F' (Frobenius), 'I' (infinity), 'O' (one)
}
```

**Test Strategy**:

- Known matrix norms from textbooks
- Symmetry properties (e.g., ||A|| = ||A^T|| for Frobenius)
- Scaling properties (e.g., ||cA|| = |c| * ||A||)
- Precision variants verified independently

**Estimated Effort**: 3-4 days (includes testing)

---

### 1b: Householder Reflections & Rotations (18 operations)

**Rationale**: Fundamental geometric operations used in QR decomposition and eigenvalue algorithms

**Operations to Implement**:

```
Householder Operations (12 operations):
  - SLARFG, DLARFG, CLARFG, ZLARFG (generate reflection)
  - SLARF,  DLARF,  CLARF,  ZLARF  (apply reflection)
  - SLARFT, DLARFT, CLARFT, ZLARFT (form triangular factor)

Rotations (6 operations):
  - SLARTG, DLARTG, CLARTG, ZLARTG (generate Givens rotation)
  - SLARTV, DLARTV, CLARTV, ZLARTV (apply rotations)
```

**Implementation Pattern**:

```c
// SLARFG: Generate elementary reflector H = I - tau*v*v^T/2
// Given vector x = [alpha; x_rest], compute H, tau such that:
// H*x = [beta; 0]

void slarfg_ref(int n, float *alpha, float *x, int incx, float *tau) {
    // Compute tau and v from x[1:n-1]
    // Normalize reflection
}
```

**Test Strategy**:

- Verify orthogonality (H^T * H = I)
- Verify reflection property (H*x has zeros in tail)
- Numerical stability under extreme conditions
- Comparison with reference implementations

**Estimated Effort**: 4-5 days

---

### 1c: Scaling & Equilibration (14 operations)

**Rationale**: Condition the problem before factorization for improved numerical stability

**Operations to Implement**:

```
Scaling Operations (14 operations):
  - SLASCL, DLASCL, CLASCL, ZLASCL (scale matrix)
  - SLAQGE, DLAQGE, CLAQGE, ZLAQGE (equilibrate general matrix)
  - SLAQSY, DLAQSY, CLAQSY, ZLAQSY (equilibrate symmetric)
  - SLAQHE, DLAQHE, CLAQHE, ZLAQHE (equilibrate Hermitian)
  Plus: SLACPY, DLACPY, CLACPY, ZLACPY (copy matrix)
```

**Implementation Pattern**:

```c
// SLASCL: Scale matrix elements by CFROM/CTO
void slascl_ref(char type, int kl, int ku, float cfrom, float cto,
                int m, int n, float *A, int lda) {
    // Type: 'G' (general), 'L' (lower), 'U' (upper), etc.
    // Safely compute scale factor to avoid over/underflow
}
```

**Test Strategy**:

- Verify invariants after scaling
- Test overflow/underflow prevention
- Different matrix types (full, triangular, banded)

**Estimated Effort**: 2-3 days

---

### 1d: Sorting & Utility Functions (22 operations)

**Rationale**: Support functions for eigenvalue ordering, convergence testing, etc.

**Operations to Implement**:

```
Basic Utilities (22 operations):
  - ILAENV - Query optimal block size
  - ILAUPLO - Parse uplo parameter
  - ILADIAG - Parse diag parameter
  - LSAME - Case-insensitive string compare
  - LAMCH - Machine precision constants
  - SLASRT, DLASRT - Sort vector
  - Plus: SLASET, DLASET, CLASET, ZLASET (set matrix values)
  Plus: SLASSQ, DLASSQ, CLASSQ, ZLASSQ (scale-free sum-of-squares)
```

**Test Strategy**:

- Straightforward testing (most are simple utilities)
- Verify correctness of returned machine constants
- Test parameter validation

**Estimated Effort**: 2-3 days

---

## Priority 2: Factorization Operations (80 operations)

### 2a: LU Factorization & Solvers (16 operations)

**Rationale**: Foundation for solving general linear systems A*x = b

**Operations to Implement**:

```
LU Factorization:
  - SGETRF, DGETRF, CGETRF, ZGETRF (compute LU, PA = LU)
  - SGETRI, DGETRI, CGETRI, ZGETRI (compute inverse from LU)
  - SGETRS, DGETRS, CGETRS, ZGETRS (solve using LU)
  
Specialized:
  - SGESV, DGESV, CGESV, ZGESV (driver: factor and solve)
  - SGESVX, DGESVX, CGESVX, ZGESVX (expert: with refinement, condition estimates)
```

**Implementation Strategy**:

- Use BLAS L1/L2/L3 operations as building blocks
- SGETRF: Implement using partial pivoting with BLAS3 updates
- SGETRI: Compute inverse via triangular solve
- SGETRS: Direct triangular solves

**Test Strategy**:

- Solve known systems (identity matrix, etc.)
- Verify L*U reconstruction of A
- Compare computed solution with reference
- Test ill-conditioned matrices
- Verify error estimates in expert drivers

**Estimated Effort**: 5-6 days

---

### 2b: QR Factorization & Operations (16 operations)

**Rationale**: Numerically stable factorization for least-squares and eigenvalue problems

**Operations to Implement**:

```
QR Factorization:
  - SGEQRF, DGEQRF, CGEQRF, ZGEQRF (compute QR)
  - SGERQF, DGERQF, CGERQF, ZGERQF (compute RQ)
  
Reconstruction:
  - SORGQR, DORGQR, CUNGQR, ZUNGQR (form Q matrix from QR)
  - SORMQR, DORMQR, CUNMQR, ZUNMQR (apply Q to matrix)
  
Specialized variants:
  - SGEQP3, DGEQP3, CGEQP3, ZGEQP3 (QR with column pivoting)
  - SGEQPF, DGEQPF, CGEQPF, ZGEQPF (deprecated QR pivot)
```

**Implementation Dependencies**:

- LARFG (generate Householder)
- LARFT (form triangular factor)
- LARF (apply Householder)

**Test Strategy**:

- Verify orthogonality of Q (Q^T*Q ≈ I)
- Reconstruct A = Q*R
- Compare with LAPACK reference
- Test with tall-thin and short-wide matrices

**Estimated Effort**: 5-6 days

---

### 2c: Cholesky & Symmetric Factorizations (16 operations)

**Rationale**: Fast factorization for symmetric positive-definite systems

**Operations to Implement**:

```
Cholesky:
  - SPOTRF, DPOTRF, CPOTRF, ZPOTRF (compute Cholesky)
  - SPOTRI, DPOTRI, CPOTRI, ZPOTRI (compute inverse)
  - SPOTRS, DPOTRS, CPOTRS, ZPOTRS (solve)
  
Symmetric Indefinite:
  - SSYTRF, DSYTRF, CSYTRF, ZSYTRF (compute LDL^T)
  - SSYTRI, DSYTRI, CSYTRI, ZSYTRI (compute inverse)
  - SSYTRS, DSYTRS, CSYTRS, ZSYTRS (solve)
```

**Implementation Pattern**:

```c
// SPOTRF: Cholesky factorization A = L*L^T (lower)
// Compute L recursively using BLAS operations
int spotrf_ref(char uplo, int n, float *A, int lda) {
    // Use level-3 BLAS for efficiency
    // Check for positive definiteness during factorization
}
```

**Test Strategy**:

- Reconstruct A from factors
- Solve test systems
- Verify positive definiteness checking
- Compare with reference implementations

**Estimated Effort**: 4-5 days

---

### 2d: SVD & Bidiagonal Reduction (12 operations)

**Rationale**: Singular Value Decomposition for pseudo-inverse, rank compression, etc.

**Operations to Implement**:

```
SVD:
  - SGESDD, DGESDD, CGESDD, ZGESDD (SVD, divide-and-conquer)
  - SGESVD, DGESVD, CGESVD, ZGESVD (SVD, basic driver)
  
Bidiagonalization:
  - SGEBRD, DGEBRD, CGEBRD, ZGEBRD (reduce to bidiagonal)
  - SORMBR, DORMBR, CUNMBR, ZUNMBR (apply transformation)
```

**Testing Strategy**:

- Verify U*Sigma*V^T = A
- Test rank computation
- Verify orthogonality of U, V
- Compare singular values with reference

**Estimated Effort**: 6-7 days (SVD algorithms are complex)

---

## Priority 3: Eigenvalue/Singular Value Operations (60 operations)

### 3a: Symmetric Eigenvalue Solvers (12 operations)

**Rationale**: Solve A*x = λ*x for symmetric/Hermitian matrices

**Operations to Implement**:

```
Symmetric EVD:
  - SSYEV,  DSYEV,  CSYEV,  ZSYEV   (eigenvalues/vectors)
  - SSYEVD, DSYEVD, CSYEVD, ZSYEVD  (divide-and-conquer variant)
  - SSYEVX, DSYEVX, CSYEVX, ZSYEVX  (eigenvalues in range)
  
Hermitian EVD:
  - CHEEV,  ZHEEV   (eigenvalues/vectors)
  - CHEEVD, ZHEEVD  (divide-and-conquer)
  - CHEEVX, ZHEEVX  (in range)
```

**Dependencies**:

- Tridiagonalization (SYTRD)
- Tridiagonal EVD (STEQR, STEBZ, STEIN)

**Testing Strategy**:

- Verify A*x = λ*x
- Verify orthogonality of eigenvectors
- Compare with known eigen pairs
- Test with various matrix sizes and condition numbers

**Estimated Effort**: 8-10 days

---

### 3b: General Eigenvalue Solvers (12 operations)

**Similar to symmetric but handles general matrices*\*

**Operations to Implement**:

```
General EVD:
  - SGEEV, DGEEV, CGEEV, ZGEEV (eigenvalues/eigenvectors)
```

**Complexity**: General EVD uses QR algorithm (Hessenberg reduction + QR iteration)

**Estimated Effort**: 10-12 days

---

### 3c: Status: Generalized Eigenvalue (8 operations)

**Operations to Implement**:

```
Generalized EVD:
  - SSYGV, DSYGV, CSYGV, ZSYGV (A*x = λ*B*x, symmetric)
  - CHEGV, ZHEGV (Hermitian)
```

**Estimated Effort**: 6-8 days

---

## Phase 3 Implementation Timeline

### Week 1: Core Auxiliary Functions

- Days 1-2: Implement norms, condition estimation (16 ops)
- Days 3-4: Implement Householder reflections (18 ops)
- Days 5: Scaling and equilibration utilities (14 ops)
- **Deliverable**: 48 auxiliary operations, comprehensive testing

### Week 2: Factorizations Part 1

- Days 1-2: LU factorization (GETRF, GETRI, GETRS) + driver
- Days 3-4: Cholesky factorization (POTRF, POTRI, POTRS)
- Day 5: Testing and validation
- **Deliverable**: 8 core factorizations, all precisions

### Week 3: Factorizations Part 2 & Eigenvalue Prep

- Days 1-3: QR factorization (GEQRF, ORGQR, ORMQR, GEQP3)
- Days 4-5: SVD and bidiagonalization
- **Deliverable**: 16 more factorizations, SVD working

### Week 4: Eigenvalue Solvers

- Days 1-4: Symmetric/Hermitian eigenvalue (SYEV, HEEV, XEEVD, XEEVX)
- Day 5: Validation and benchmarking
- **Deliverable**: 12+ eigenvalue operations

### Week 5: Polish & Generalize

- Days 1-3: General eigenvalue (GEEV)
- Days 4-5: Generalized eigenvalue (SYGV, CHEGV)
- **Deliverable**: Complete eigenvalue solver suite

---

## Testing Infrastructure

### Create Parallel Test Structure

Similar to BLAS tests but for LAPACK:

```
tests/
  ├── test_lapack_auxiliary.c     (70 tests)
  ├── test_lapack_factorizations.c (80 tests)
  ├── test_lapack_eigenvalues.c    (60 tests)
  └── test_lapack_advanced.c       (40 tests)
```

### Test Patterns

Each test will:

1. Generate test matrix (known properties)
2. Call LAPACK operation
3. Verify mathematical properties (A = L*U, Q^T*Q = I, etc.)
4. Compare with reference values where available
5. Report pass/fail with tolerance

### Numerical Tolerance

- Single precision (S/C): tol = 1e-5
- Double precision (D/Z): tol = 1e-12
- Adjusted for condition number of test matrices

---

## Success Criteria for Phase 3

### Per Operation

- [ ] Reference implementation in C23
- [ ] All precision variants (S/D/C/Z) working
- [ ] Test cases pass with numerical tolerance
- [ ] Builds cleanly (warnings only expected)
- [ ] Git history clean with descriptive commits

### Overall Phase 3

- [ ] 250 LAPACK operations implemented
- [ ] 250+ test cases with 100% pass rate
- [ ] Library builds cleanly
- [ ] Documentation complete
- [ ] Ready for Phase 4 (advanced operations)

---

## Dependencies & Prerequisites

### ✅ Already Available

- BLAS L1/L2/L3 operations (all tested)
- Build infrastructure (CMake + Ninja)
- Test framework pattern (proven successful)
- C23 compiler support (Clang/GCC)

### To Be Created

- LAPACK-specific test utilities
- Reference matrix generation functions
- Eigenvalue/singular value comparison tools

---

## Risk Mitigation

| Risk | Mitigation |
|------|-----------|
| Complexity of eigenvalue algorithms | Start with tridiagonal QR, build up to general case |
| Numerical precision issues | Use established algorithms (Golub-Van Loan, Trefethen-Bau) |
| Interdependencies between operations | Implement in order: Aux → Factorization → Eigenvalue |
| Large scope (840 operations total) | Focus on core 250 first; auxiliary skeleton already in place |

---

## Phase 4 & Beyond

### Phase 4: Advanced LAPACK Operations (250+ operations)

- Banded matrix operations
- Packed storage formats  
- Triangular/symmetric specialized routines
- Iterative refinement and error bounds

### Phase 5: Integration & Performance

- Profile and optimize critical paths
- Integrate with faster-blaster dispatcher
- Benchmark against vendor libraries
- Complete documentation suite

---

## Conclusion

Phase 3 represents the transition from core linear algebra (BLAS) to advanced decompositions and eigenvalue problems (LAPACK). The systematic approach proven in Phases 1-2b provides a clear roadmap for success:

1. **Week 1-2**: Auxiliary functions (enablers)
2. **Week 2-4**: Factorizations (basic solvers)
3. **Week 4-5**: Eigenvalue solvers (advanced analytics)
4. **Ongoing**: Testing and validation

**Target**: 250 LAPACK operations implemented and tested by end of Phase 3

**GO/NO-GO Decision Point**: End of Week 1 - evaluate if auxiliary functions working; if so, proceed full-speed to Week 5 target.

---

**Prepared by**: Copilot Agent  
**Date**: February 19, 2026  
**Status**: ✅ READY FOR APPROVAL & EXECUTION
