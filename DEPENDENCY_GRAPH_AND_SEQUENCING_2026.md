# IMPLEMENTATION DEPENDENCY GRAPH & SEQUENCING
## faster-blaster-reference: Critical Path Analysis for 100% Completion

---

## SECTION 1: DEPENDENCY LAYERS OVERVIEW

All 1,288 BLAS+LAPACK operations follow a **strict dependency hierarchy**. Operations cannot be correctly validated until their dependencies are complete.

### High-Level Layer Structure

```
LAYER 0: BLAS Level 1
  ├─ Core math (SWAP, COPY, SCAL)
  ├─ Reductions (DOT, ASUM, NRM2, AMAX)
  └─ Rotations (ROT, ROTG)
        ↓ [Every other operation depends on L1]

LAYER 1: BLAS Level 2 & 3
  ├─ GEMV, GER (matrix-vector: needs AXPY, DOT)
  ├─ TRMV, TRSV (triangular: needs SCAL, AXPY)
  ├─ SYMV, SYRK (symmetric: needs GEMV, AXPY)
  ├─ GEMM (matrix-matrix: needs AXPY, DOT internally)
  └─ TRMM, TRSM (triangular MM: needs GEMM, AXPY)
        ↓ [LAPACK now depends on complete BLAS]

LAYER 2: Factorization Suite (Independent)
  ├─ LU: GETRF → {GETRS, GETRI}
  ├─ Cholesky: POTRF → {POTRS, POTRI}
  ├─ QR: GEQRF → {ORGQR, ORMQR}
  └─ Others: LQ, RQ, QL, RZ (similar structure)
        ↓ [Eigenvalue algorithms build on factorizations]

LAYER 3: Tridiagonal/Bidiagonal Reductions
  ├─ SYTRD: reduce symmetric → tridiagonal
  ├─ GEBRD: reduce general → bidiagonal
  └─ GEHRD: reduce general → Hessenberg
        ↓ [Eigenvalue algorithms need these reductions]

LAYER 4a: QR Algorithm (Non-Symmetric Eigenvalues)
  ├─ STEQR, STEBZ (tridiagonal eigenvalues)
  ├─ LAHQR, LAQR0 (Hessenberg QR iteration)
  ├─ TREVC (eigenvectors from Schur form)
  └─ Drivers: GEEV, GEES
        ↓ [Can proceed independently of Layer 4b]

LAYER 4b: QZ Algorithm (Generalized Eigenvalues) ← BOTTLENECK
  ├─ SGGHRD (reduce to gen. Hessenberg)
  ├─ SHGEQZ (QZ iteration) ← Most complex algorithm
  ├─ TGSEN, TGEXC (reordering)
  ├─ TGSNA, TGSYL (condition numbers, Sylvester)
  └─ Drivers: GGEV, GGES
        ↓ [Most time consumed here]

LAYER 5: Eigenvalue Utilities & Refinement
  ├─ Condition number estimation
  ├─ Eigenvector refinement (iterative improvement)
  └─ Eigenvalue diagnostic routines
        ↓ [Optional optimization layer]

LAYER 6: Auxiliary Utilities (Support Functions)
  ├─ LASCL, LASSQ (scaling, sum of squares)
  ├─ LARFG, LARTG (Householder, Givens)
  ├─ Matrix norms, equilibration
  └─ Error handling, workspace allocation
        ↓ [Already complete - mostly validation needed]

LAYER 7: Advanced (Batched, Mixed-Precision)
  ├─ Batched BLAS (future extension)
  ├─ Mixed-precision GEMM (future extension)
  └─ Structured sparse operations (future extension)
        ↓ [Phase 10+ - after core 100% complete]
```

---

## SECTION 2: CRITICAL DEPENDENCIES BY CATEGORY

### BLAS Level 1 → Everything Else

**MUST COMPLETE FIRST**

Dependencies:
```
SDOT ← no prerequisites
SAXPY ← no prerequisites
SNRM2 ← SDOT (uses similar accumulation)
SROT ← no prerequisites
```

**Blocks**:
- Every BLAS L2/L3 operation
- All LAPACK factorizations
- All eigenvalue algorithms

**Prerequisite check before proceeding**: Every BLAS L1 operation must pass:
- Correctness tests (output matches reference)
- Edge case tests (zero, NaN, Inf, denormals)
- Precision tests (show Kahan improvement if used)
- Stride tests (incx=1, incx>1, incx<0)

---

### BLAS Level 2 → BLAS Level 3 & LAPACK

**Partial dependency**: Some L3 operations might use L2 internally

```
GEMV ← GEMM internal implementation (sometimes)
        but often GEMM is direct (not via GEMV)

GEMM prerequisites:
├─ AXPY (vector addition) ← L1
├─ DOT (dot product) ← L1
└─ All Level 2 on rare paths
```

**Blocks**:
- GEMM (matrix multiply) - critical operation
- All LAPACK factorization kernels
- All eigenvalue algorithm kernels

---

### Factorizations → Eigenvalue Algorithms

**Hard dependency structure**:

```
SYTRD (symmetry reduce)
  ↓ must complete before
STEQR (tridiagonal eigenvalues)
  ↓ must complete before
SYEV (driver: eigenvalues + eigenvectors)

GEHRD (general Hessenberg reduce)
  ↓ must complete before
LAHQR (Hessenberg QR iteration)
  ↓ must complete before
TREVC (eigenvectors from Schur)
  ↓ must complete before
GEEV (driver)
```

**Cannot skip**: Every step must be complete and tested before next.

---

### QR vs QZ Algorithms - **Can Proceed in Parallel**

**Good news**: Non-symmetric eigenvalues (via QR) and generalized eigenvalues (via QZ) are independent paths after Hessenberg reduction.

```
                    ↓ GEHRD (both need this)
                    ↓
            ┌───────┴───────┐
            ↓               ↓
        LAHQR               SGGHRD
        (QR iter)           (Gen. Hessenberg)
        (Phase 4a)          (Phase 5a)
        [~3 weeks]          [~2 weeks in parallel]
            ↓               ↓
        TREVC               SHGEQZ
        (QR eigen)          (QZ iter) ← MOST COMPLEX
        [~2 weeks]          [~3-4 weeks, critical path]
            ↓               ↓
        GEEV, GEES          GGEV, GGES
        [~1 week]           [~2 weeks, includes reordering]
```

**Parallelization strategy**: 
- While one developer works on QR (Phase 4a, ~3 weeks)
- Another developer works on QZ (Phase 5, ~4-5 weeks)
- Both ready for testing within 4-5 weeks total (parallel work)

---

## SECTION 3: OPERATION-BY-OPERATION SEQUENCING

### SEQUENCE 1: BLAS Level 1 Reconstruction (Priority: CRITICAL)

**Dependencies**: None (foundation)

| Priority        | Operation                             | Dependencies | Est. Time     | Current Status | Corruption?      |
| --------------- | ------------------------------------- | ------------ | ------------- | -------------- | ---------------- |
| 1.1             | SWAP (4×)                             | None         | 2h            | Complete       | Some             |
| 1.2             | SCAL (4×)                             | None         | 2h            | Complete       | Some             |
| 1.3             | COPY (4×)                             | None         | 2h            | Complete       | Some             |
| 1.4             | AXPY (4×)                             | None         | 3h            | Complete       | Minimal          |
| 1.5             | DOT (4×)                              | None         | 3h            | Complete       | Some             |
| 1.6             | SDOT (special: extended accumulation) | None         | 2h            | Complete       | Some             |
| **Sum Phase 1** | **BLAS L1 total**                     | **None**     | **~14 hours** | **~85%**       | **9 operations** |

**Validation checkpoints**:
- ✓ All 4 precision variants work (S/D/C/Z)
- ✓ Kahan summation applied to DOT variants
- ✓ FMA used in AXPY where beneficial
- ✓ All edge cases tested (zero, NaN, Inf, denormals, negative strides)

---

### SEQUENCE 2: BLAS Level 2 Reconstruction (Priority: CRITICAL)

**Dependencies**: BLAS L1 ✓

| Priority        | Operation                                            | Dependencies | Est. Time     | Current Status | Corruption?        |
| --------------- | ---------------------------------------------------- | ------------ | ------------- | -------------- | ------------------ |
| 2.1             | GEMV (4×)                                            | AXPY, DOT    | 4h            | ~80%           | Some               |
| 2.2             | GER/GERU/GERC (4×)                                   | AXPY         | 4h            | ~60%           | Many               |
| 2.3             | GBMV (4×)                                            | AXPY, DOT    | 3h            | ~70%           | Some               |
| 2.4             | SYMV (4×)                                            | AXPY, DOT    | 4h            | ~75%           | Some               |
| 2.5             | SYRK, SYR2K, others                                  | AXPY         | 6h            | ~60%           | Many               |
| 2.6             | HERMITIAN (C/Z only): CHEMV, CHER, CHPR, etc. (12×)  | AXPY, DOT    | 8h            | ~50%           | Most               |
| 2.7             | TRIANGULAR: TRMV, TRSV, TBMV, TBSV, TPMV, TPSV (24×) | AXPY, SCAL   | 10h           | ~65%           | Many               |
| **Sum Phase 2** | **BLAS L2 total**                                    | **BLAS L1**  | **~40 hours** | **~60%**       | **~36 operations** |

**Validation checkpoints**:
- ✓ All matrix-vector operations produce correct output shapes
- ✓ Stride handling verified (both matrix and vector)
- ✓ Complex operations handle conjugate transpose correctly
- ✓ Hermitian operations exploit symmetry (only access lower/upper triangle)
- ✓ Triangular operations fast-path when inc=1
- ✓ All edge cases: zero matrix, identity matrix, zero vectors

---

### SEQUENCE 3: BLAS Level 3 Reconstruction (Priority: CRITICAL)

**Dependencies**: BLAS L1 & L2 ✓

| Priority        | Operation                  | Dependencies             | Est. Time     | Current Status | Corruption?        |
| --------------- | -------------------------- | ------------------------ | ------------- | -------------- | ------------------ |
| 3.1             | GEMM (4×)                  | AXPY, DOT (internal use) | 6h            | ~70%           | Some               |
| 3.2             | SYMM (4×)                  | GEMM                     | 4h            | ~60%           | Some               |
| 3.3             | HEMM (4×, C/Z only)        | GEMM                     | 4h            | ~50%           | Many               |
| 3.4             | TRMM (4×)                  | GEMM, SCAL               | 6h            | ~65%           | Some               |
| 3.5             | TRSM (4×)                  | GEMM, TRSV logic         | 6h            | ~60%           | Some               |
| 3.6             | SYRK, SYR2K (4×)           | GEMM                     | 6h            | ~55%           | Many               |
| 3.7             | HERK, HER2K (4×, C/Z only) | GEMM                     | 6h            | ~50%           | Many               |
| **Sum Phase 3** | **BLAS L3 total**          | **BLAS L1, L2**          | **~40 hours** | **~45%**       | **~60 operations** |

**Validation checkpoints**:
- ✓ GEMM correctness against reference (matrix multiply)
- ✓ Kahan/compensated summation improves accuracy
- ✓ FMA used throughout accumulation
- ✓ All transpose combinations (N, T, C) work
- ✓ Scaling (alpha, beta) handled correctly
- ✓ All edge cases: singular matrices, rank-1 updates, zero scalars

**BLAS PHASES TOTAL**: ~94 hours (~12 working days)

---

### SEQUENCE 4: LAPACK Factorization Validation (Priority: HIGH)

**Dependencies**: BLAS L1, L2, L3 ✓

**Status**: All factorizations already ~100% complete. This phase = validation + precision enhancement only.

| Priority        | Operation                     | Dependencies | Est. Time     | Current Status | Precision Work        |
| --------------- | ----------------------------- | ------------ | ------------- | -------------- | --------------------- |
| 4.1             | LU: GETRF, GETRS, GETRI       | BLAS         | 4h            | ✓100%          | FMA application       |
| 4.2             | Cholesky: POTRF, POTRS, POTRI | BLAS         | 3h            | ✓100%          | Kahan refinement      |
| 4.3             | QR: GEQRF, ORGQR, ORMQR       | BLAS         | 4h            | ✓95%           | Householder precision |
| 4.4             | LQ, RQ, QL, RZ                | BLAS         | 6h            | ✓90%           | Similar to QR         |
| **Sum Phase 4** | **Factorizations**            | **BLAS**     | **~17 hours** | **~95%**       | Quick pass            |

**Validation checkpoints**:
- ✓ All factorizations still work with new BLAS
- ✓ Precision improvements quantified (accuracy comparison)
- ✓ Edge cases: singular/near-singular matrices, zero columns

---

### SEQUENCE 5: Tridiagonal Eigenvalue Path (Priority: HIGH)

**Dependencies**: BLAS ✓, Factorizations ✓

| Priority        | Operation                                 | Dependencies             | Est. Time     | Current Status | Implementation Approach            |
| --------------- | ----------------------------------------- | ------------------------ | ------------- | -------------- | ---------------------------------- |
| 5.1             | SYTRD (reduce symmetric → tridiagonal)    | BLAS, POTRF              | 4h            | ~85%           | Complete + precision               |
| 5.2             | HETRD (Hermitian version, C/Z)            | SYTRD logic              | 2h            | ~60%           | Similar to SYTRD                   |
| 5.3             | PTTRF (tridiagonal Cholesky)              | POTRF                    | 6h            | ~40%           | **NEW: Implement full algorithm**  |
| 5.4             | PTTRS (tridiagonal solve)                 | PTTRF                    | 4h            | ~30%           | **NEW: Standard triangular solve** |
| 5.5             | PTCON (tridiagonal condition)             | PTTRF, PTTRS             | 4h            | ~20%           | **NEW: Condition estimation**      |
| 5.6             | PTRFS (tridiagonal refinement)            | PTCON, PTTRS             | 4h            | ~10%           | **NEW: Iterative improvement**     |
| 5.7             | STEQR (tridiagonal eigenvalues via QR)    | SYTRD                    | 6h            | ~70%           | Complete QR iteration              |
| 5.8             | STEBZ (eigenvalues by bisection)          | SYTRD                    | 6h            | ~60%           | **NEW: Bisection algorithm**       |
| 5.9             | STEIN (eigenvectors by inverse iteration) | STEBZ                    | 6h            | ~40%           | **NEW: Inverse iteration method**  |
| 5.10            | STEV, STEVX, STEVD (tridiagonal drivers)  | All above                | 4h            | ~50%           | **NEW: Driver integration**        |
| **Sum Phase 5** | **Tridiagonal Eigenvalue**                | **BLAS, Factorizations** | **~46 hours** | **~50%**       | **~80 hours actual**               |

**Critical operations for full implementation**:
- PTTRF/PTTRS: Standard tridiagonal LU factorization (straightforward)
- STEBZ: Eigenvalue bisection method (moderate complexity)
- STEIN: Inverse iteration eigenvectors (moderate complexity)
- STEQR: QR iteration for eigenvalues (existing, needs completion)

**Validation checkpoints**:
- ✓ Reduced matrices actually tridiagonal (check band structure)
- ✓ Eigenvalues match MATLAB/NumPy eig()
- ✓ Eigenvectors orthonormal (Q^T Q ≈ I)
- ✓ Reconstruction: A = Q Λ Q^T

---

### SEQUENCE 6: Hessenberg QR Algorithm (Priority: VERY HIGH)

**Dependencies**: BLAS ✓, Factorizations ✓

**This is the second most complex algorithm (after QZ)**

| Priority        | Operation                                         | Dependencies             | Est. Time     | Current Status | Implementation                               |
| --------------- | ------------------------------------------------- | ------------------------ | ------------- | -------------- | -------------------------------------------- |
| 6.1             | GEHRD (reduce to Hessenberg)                      | BLAS, GEQRF              | 4h            | ~70%           | Complete + precision                         |
| 6.2             | ORGHR (generate Q from Hessenberg)                | GEHRD                    | 2h            | ~65%           | Similar to ORGQR                             |
| 6.3             | ORMHR (multiply by Q from Hessenberg)             | GEHRD                    | 3h            | ~70%           | Similar to ORMQR                             |
| 6.4             | LAHQR (basic Hessenberg QR iteration)             | GEHRD                    | 10h           | ~30%           | **NEW: QR algorithm for Hessenberg**         |
| 6.5             | LAQR0, LAQR1, LAQR2, LAQR3 (aggressive deflation) | LAHQR                    | 8h            | ~10%           | OPTIONAL (optimization) - defer to Phase 10  |
| 6.6             | TREVC (eigenvectors from Schur)                   | LAHQR, ORMHR             | 8h            | ~40%           | **NEW: Back-transform & direct computation** |
| 6.7             | GEEV driver (eigenvalues + eigenvectors)          | All above                | 4h            | ~50%           | **NEW: Driver integration**                  |
| 6.8             | GEES driver (Schur form only)                     | LAHQR                    | 2h            | ~40%           | **NEW: Simple driver**                       |
| **Sum Phase 6** | **Hessenberg QR (core)**                          | **BLAS, Factorizations** | **~41 hours** | **~40%**       | **~50-60 hours actual**                      |

**Critical new implementations**:
- **LAHQR** (10 hours): This is a real algorithm - double-shift QR with implicit shift technique
  - Reference: Golub & Van Loan, Anderson et al. LAPACK docs
  - Complexity: COMPLEX (but well-documented)
  - Precision: Use Kahan summation in inner loops, quad-precision for eigenvalue detection
  
- **TREVC** (8 hours): Back-transformation of eigenvectors
  - From Schur form back to original basis
  - Orthogonality refinement (iterative improvement)
  - Complexity: MODERATE

**Validation checkpoints**:
- ✓ Reduced matrix is Hessenberg (upper triangular + first subdiagonal)
- ✓ Eigenvalues match MATLAB eig()
- ✓ Schur form upper triangular
- ✓ Eigenvectors orthonormal
- ✓ Reconstruction: A = Q T Q^H (Schur decomposition)

---

### SEQUENCE 7: QZ Algorithm for Generalized Eigenvalues (Priority: HIGHEST - CRITICAL BOTTLENECK)

**Dependencies**: BLAS ✓, Factorizations ✓, Hessenberg reduction complete ✓

**Timeline**: This is the longest single algorithm implementation - plan 3-4 weeks

| Priority        | Operation                                | Dependencies         | Est. Time     | Current Status | Implementation                        |
| --------------- | ---------------------------------------- | -------------------- | ------------- | -------------- | ------------------------------------- |
| 7.1             | SGGHRD (gen. Hessenberg reduction)       | BLAS, GEHRD          | 6h            | ~50%           | **NEW: Simultaneous reduction**       |
| 7.2             | SHGEQZ (QZ iteration - **CRITICAL**)     | SGGHRD               | 20h           | ~30%           | **NEW: Most complex algorithm**       |
| 7.3             | TREVC variant (gen. eigenvectors)        | SHGEQZ, ORMHR        | 6h            | ~20%           | **NEW: Modify TREVC for generalized** |
| 7.4             | TGEXC (exchange diagonal blocks)         | SHGEQZ               | 4h            | ~20%           | **NEW: Schur form reordering**        |
| 7.5             | TGSEN (reorder with condition numbers)   | TGEXC, STGSYL        | 6h            | ~10%           | **NEW: Advanced reordering**          |
| 7.6             | STGSYL (Sylvester equation solver)       | BLAS                 | 8h            | ~10%           | **NEW: Equation solver**              |
| 7.7             | TGSNA (condition numbers)                | STGSYL               | 4h            | ~5%            | **NEW: Condition estimation**         |
| 7.8             | GGEV driver (eigenvalues + eigenvectors) | All above            | 4h            | ~10%           | **NEW: Driver integration**           |
| 7.9             | GGES driver (Schur form)                 | SHGEQZ               | 2h            | ~15%           | **NEW: Simple driver**                |
| **Sum Phase 7** | **QZ Algorithm (full)**                  | **BLAS, Hessenberg** | **~60 hours** | **~20%**       | **~80-100 hours actual**              |

**Most critical single operation: SHGEQZ (20 hours)**
- This is the QZ algorithm - most complex numerical algorithm in LAPACK
- Reference: 
  - Golub & Van Loan, "Matrix Computations", Chapter 7
  - Anderson et al., "LAPACK Users' Guide"
  - LAPACK source code (dhgeqz.f for reference)
- Algorithm stages:
  1. Initialization (5% of time)
  2. Deflation detection (15%)
  3. Double-shift QZ iteration (70%) ← Most complex
  4. Convergence checking (10%)
- Precision strategy:
  - Kahan summation in inner loop
  - Quad-precision for eigenvalue detection (is it converged?)
  - Special handling for small pivots
  - Iterative refinement for ill-conditioned problems

**Implementation strategy for SHGEQZ**:
```
Week 1: Algorithm study + pseudocode
Week 2: Core QZ iteration implementation
Week 3: Deflation & convergence logic
Week 4: Testing, refinement, edge cases
```

**Validation checkpoints**:
- ✓ Reduced matrices are generalized Hessenberg: A upper Hessenberg, B upper triangular
- ✓ Eigenvalues match MATLAB qz()
- ✓ Schur form orthogonal/unitary
- ✓ Generalized Schur decomposition: A = U*S*V^H, B = U*T*V^H
- ✓ Infinite eigenvalues detected correctly (when B singular)
- ✓ Compare against 50 test generalized eigenvalue problems

**Why this matters**: 
- Generalized eigenvalue problems appear in:
  - Vibration analysis (structural dynamics)
  - Control systems (descriptor systems)
  - Stability analysis (bifurcation problems)
  - Optimization (generalized Rayleigh quotient)

---

### SEQUENCE 8: Eigenvalue Reordering (Priority: HIGH, after QZ complete)

**Dependencies**: QZ algorithm complete ✓

| Priority        | Operation                                 | Dependencies         | Est. Time     | Current Status | Implementation                          |
| --------------- | ----------------------------------------- | -------------------- | ------------- | -------------- | --------------------------------------- |
| 8.1             | STREXC (exchange adjacent blocks)         | LAHQR                | 4h            | ~20%           | **NEW: Block exchange logic**           |
| 8.2             | STRSEN (reorder Schur form, condition #)  | TREXC                | 6h            | ~10%           | **NEW: Reorder + condition estimation** |
| 8.3             | TRSNA (condition numbers for eigenvalues) | LAHQR output         | 4h            | ~5%            | **NEW: Sensitivity analysis**           |
| 8.4             | TGSYL (Sylvester equation solver)         | LU                   | 8h            | ~10%           | **NEW: AX - XB = C solver**             |
| 8.5             | Generalized Trexc, Trsen, Tgsna           | QZ versions          | 12h           | ~5%            | **NEW: Gen. versions of above**         |
| **Sum Phase 8** | **Eigenvalue Reordering**                 | **QR + QZ complete** | **~34 hours** | **~10%**       | **~50 hours actual**                    |

**Validation checkpoints**:
- ✓ Eigenvalues still correct after reordering
- ✓ Schur form still orthogonal after reordering
- ✓ Condition numbers reflect actual sensitivity
- ✓ Generalized Schur form still valid after reordering

---

### SEQUENCE 9: Auxiliary & Recovery (Priority: MEDIUM, can be done in parallel)

**Dependencies**: Core algorithms complete ✓ (but can start anytime)

| Item                      | Count   | Est. Time     | Current Status | Recovery Strategy            |
| ------------------------- | ------- | ------------- | -------------- | ---------------------------- |
| Corrupted auxiliary files | 31      | 8h            | ~95% complete  | Regenerate from templates    |
| Missing utility functions | 10      | 6h            | ~80%           | Generate from specifications |
| **Sum Phase 9**           | **~41** | **~14 hours** |                | Quick recovery pass          |

**Parallelization**: This can happen in parallel with Phase 7 QZ work - different developer.

---

### SEQUENCE 10: Precision & Testing Suite (Priority: MEDIUM, Phase 8 from roadmap)

**Dependencies**: All algorithms complete ✓

| Task                                        | Est. Time     | Purpose                                    |
| ------------------------------------------- | ------------- | ------------------------------------------ |
| Kahan summation validation                  | 8h            | Verify precision improvements              |
| Quad-precision testing                      | 6h            | Test quad-precision intermediates          |
| Special value testing (NaN, Inf, denormals) | 10h           | Edge case coverage                         |
| Precision characterization                  | 6h            | Document precision achieved vs theoretical |
| Comprehensive correctness tests             | 12h           | Full 1,288 operations validation           |
| **Sum Phase 10**                            | **~42 hours** | **Validation layer**                       |

---

## SECTION 4: TIMELINE SYNTHESIS

### Sequential Implementation Plan (Single Developer)

```
PHASE 1: BLAS Foundation (2 weeks)
├─ BLAS L1: ~14 hours (2-3 days)
├─ BLAS L2: ~40 hours (1 week)
├─ BLAS L3: ~40 hours (1 week)
└─ Testing + precision validation: ~8 hours (1 day)
Result: All 312 BLAS operations complete & tested

PHASE 2: Factorizations Validation (1 week)
├─ LU, Cholesky, QR, etc.: ~17 hours (2 days)
├─ Precision enhancement pass: ~8 hours (1 day)
└─ Testing: ~8 hours (1 day)
Result: All 50 factorization algorithms validated

PHASE 3: Tridiagonal Eigenvalue (2-3 weeks)
├─ New implementations (PTTRF/PTTRS/STEBZ/STEIN): ~80 hours (2 weeks)
├─ Driver assembly: ~4 hours
└─ Testing suite: ~8 hours
Result: All tridiagonal eigenvalue algorithms complete

PHASE 4: Hessenberg QR Algorithm (2-3 weeks)
├─ Hessenberg reduction validation: ~9 hours
├─ NEW LAHQR algorithm: ~50 hours (2 weeks)
├─ TREVC eigenvectors: ~8 hours
├─ Drivers: ~4 hours
└─ Testing: ~10 hours
Result: All non-symmetric eigenvalue algorithms complete

PHASE 5: QZ Algorithm - **CRITICAL BOTTLENECK** (3-4 weeks)
├─ Generalized Hessenberg: ~6 hours
├─ **NEW SHGEQZ algorithm: ~80 hours** (3-4 weeks) ← Most time here
├─ Reordering (TGEXC, TGSEN): ~10 hours
├─ Drivers: ~4 hours
└─ Testing: ~15 hours
Result: All generalized eigenvalue algorithms complete

PHASE 6: Auxiliary & Recovery (1 week, parallel to Phase 5)
├─ Restore corrupted files: ~8 hours
├─ Complete missing utilities: ~6 hours
└─ Testing: ~4 hours
Result: All auxiliary files restored

PHASE 7: Precision & Testing (1-2 weeks)
├─ Kahan/Quad precision validation: ~20 hours
├─ Special value testing: ~10 hours
├─ Correctness suite: ~12 hours
└─ Documentation: ~10 hours
Result: 100% coverage with precision characterization

TOTAL TIME: 4-5 months (16-22 weeks)
  ├─ Sequential phases 1-7: 12-16 weeks
  ├─ Phase 6 parallelized with 5: saves 1 week
  └─ Final testing & docs: 1-2 weeks
```

### Parallelized Implementation Plan (Two Developers)

```
TIMELINE: 2.5-3 months (10-13 weeks)

WEEK 1-2: Developer A + B
├─ A: BLAS L1, L2 (2 weeks)
└─ B: BLAS L3, Factorization validation (2 weeks)

WEEK 3-4: Developer A + B
├─ A: Tridiagonal eigenvalue (2 weeks)
└─ B: Hessenberg QR (complete L layers)

WEEK 5-8: Developer A || Developer B
├─ A: QZ Algorithm (4 weeks) ← Bottleneck, needs focus
└─ B: Auxiliary recovery + Precision testing (3 weeks)
└─ [B joins A for final QZ testing at end of week 7]

WEEK 9-10: Developer A + B
└─ Final testing, precision characterization, documentation

PARALLELIZATION SAVINGS: ~6-8 weeks vs sequential
```

---

## SECTION 5: CRITICAL PATH ANALYSIS

### Longest Single-Item Implementations

| Operation                               | Est. Time    | Complexity   | Risk Level |
| --------------------------------------- | ------------ | ------------ | ---------- |
| **SHGEQZ (QZ Algorithm)**               | **80 hours** | VERY COMPLEX | **HIGH**   |
| LAHQR (Hessenberg QR)                   | 50 hours     | COMPLEX      | MEDIUM     |
| STEV/STEQR (Tridiagonal Eigenvalue)     | 30 hours     | COMPLEX      | MEDIUM     |
| PTTRF/PTTRS/PTCON (Tridiagonal Solvers) | 20 hours     | MODERATE     | LOW        |
| TGSEN/TGEXC (Eigenvalue Reordering)     | 20 hours     | COMPLEX      | MEDIUM     |
| TREVC (Eigenvector Computation)         | 20 hours     | MODERATE     | LOW        |

**Critical Path** (determines total timeline):
```
BLAS (2 weeks) → Factorizations (1 week) → Tridiagonal (2 weeks) 
→ Hessenberg QR (2 weeks) → QZ Algorithm (4 weeks, single developer)
= ~11 weeks minimum with focused work
```

**Risk mitigation**:
- ✓ Start QZ algorithm early (week 6 at latest)
- ✓ Have backup reference (LAPACK source code)
- ✓ Plan extra 1-2 weeks for QZ debugging
- ✓ Unit test QZ subroutines as you implement (don't wait for full algorithm)

---

## SECTION 6: IMPLEMENTATION STRATEGY FOR COMPLEX ALGORITHMS

### For LAHQR (Hessenberg QR)

```
Step 1: Study (4 hours)
  ├─ Read: Golub & Van Loan Ch. 7.4-7.5
  ├─ Read: Anderson et al. LAPACK docs
  └─ Study: LAPACK dlahqr.f source (reference implementation)

Step 2: Algorithm Design (4 hours)
  ├─ Write pseudocode in C comments
  ├─ Identify all subroutine calls needed
  ├─ Design workspace management
  └─ Plan special case handling

Step 3: Core Implementation (20 hours)
  ├─ QR iteration loop
  ├─ Implicit shift technique
  ├─ Deflation detection
  ├─ Givens rotations for QR step
  └─ Convergence checking

Step 4: Testing (10 hours)
  ├─ Unit tests (small 3×3 matrices, trace logic)
  ├─ Standard test matrices (companion matrices, etc.)
  ├─ Compare against MATLAB
  ├─ Precision tests (Kahan summation improvement)
  └─ Edge cases (repeated eigenvalues, nearly-singular)

Step 5: Integration (6 hours)
  ├─ Integrate with GEHRD + ORGHR
  ├─ Build GEEV driver
  ├─ Full system testing
  └─ Documentation
```

### For SHGEQZ (QZ Algorithm) - **Same approach but scaled up**

```
Step 1: Study (6 hours) ← More complex algorithm
Step 2: Algorithm Design (6 hours)
Step 3: Core Implementation (50 hours) ← Longer core
Step 4: Testing (12 hours) ← More edge cases
Step 5: Integration (6 hours)
Total: 80 hours
```

---

## SECTION 7: DEPENDENCY VALIDATION GATES

**Do NOT proceed to next phase without**:

### After BLAS (Gate 1)
- [ ] All 312 BLAS operations compile without errors
- [ ] All BLAS L1 operations pass correctness tests (vs reference)
- [ ] All BLAS L2/L3 operations pass correctness tests
- [ ] Stride handling verified (inc=1, inc>1, inc<0)
- [ ] Precision improvements quantified (Kahan vs standard)
- [ ] 100% decorator coverage with C23 attributes

### After Factorizations (Gate 2)
- [ ] All factorizations still work with new BLAS
- [ ] LU + solve + inverse validated
- [ ] Cholesky + solve + inverse validated
- [ ] QR factorization + generate Q validated
- [ ] All other factorizations (LQ, RQ, QL, RZ) working

### After Tridiagonal Eigenvalue (Gate 3)
- [ ] Reduction to tridiagonal verified (band structure check)
- [ ] Eigenvalue algorithms produce results matching MATLAB eig()
- [ ] Eigenvectors orthonormal (Q^T Q ≈ I)
- [ ] Reconstruction: A ≈ Q Λ Q^T

### After Hessenberg QR (Gate 4)
- [ ] Hessenberg reduction produces upper Hessenberg form
- [ ] QR algorithm produces Schur form (upper triangular)
- [ ] Eigenvalues match MATLAB eig()
- [ ] Schur form orthogonal (T = Q^T A Q)
- [ ] TREVC produces orthonormal eigenvectors
- [ ] GEEV driver works end-to-end

### After QZ Algorithm (Gate 5) - **FINAL GATE**
- [ ] Generalized Hessenberg reduction correct
- [ ] QZ algorithm produces generalized Schur form
- [ ] Eigenvalues match MATLAB qz()
- [ ] Infinite eigenvalues detected correctly
- [ ] GGEV driver works end-to-end
- [ ] All 50 test generalized eigenvalue problems solved correctly

**If any gate fails**: Debug thoroughly before proceeding - downstream work depends on correctness.

---

## SECTION 8: DAILY STAND-UP CHECKLIST

### When working on complex algorithms (LAHQR, SHGEQZ), track:

```
Daily:
  [ ] Lines of code written
  [ ] Unit tests written
  [ ] Unit tests passing
  [ ] Remaining estimated work (re-estimate as needed)
  [ ] Blockers / questions for review
  [ ] Precision impact measurements (if applicable)

Weekly:
  [ ] Algorithm section 50% / 75% / 100% complete
  [ ] Testing coverage (% of code paths tested)
  [ ] Reference validation (comparing vs MATLAB / NumPy)
  [ ] Ready for integration? (estimate: 1 / 2 / 3 more weeks)
```

---

## CONCLUSION

**Implementation sequence is now fully specified:**

1. ✅ BLAS foundation (2 weeks): Unblock all LAPACK
2. ✅ Factorizations (1 week): Quick validation pass
3. ✅ Tridiagonal eigenvalue (2-3 weeks): Moderate complexity
4. ✅ Hessenberg QR (2-3 weeks): High complexity, non-bottleneck
5. ✅ QZ Algorithm (3-4 weeks): **CRITICAL BOTTLENECK** - highest priority
6. ✅ Eigenvalue reordering (2-3 weeks): After QZ done
7. ✅ Auxiliary recovery (1 week): Parallel work
8. ✅ Precision testing (1-2 weeks): Final validation layer

**Total: 4-5 months sequential, 2.5-3 months with 2 developers**

**Key success factors:**
- Start QZ algorithm by week 6
- Allocate 1-2 weeks buffer for QZ debugging
- Use dependency gates to prevent cascading failures
- Daily precision measurements to validate Kahan/quad improvements


