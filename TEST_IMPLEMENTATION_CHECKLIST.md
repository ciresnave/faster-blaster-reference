# Test Implementation Checklist

**Purpose**: Actionable weekly test creation roadmap  
**Format**: Checkbox list with estimated time per test  
**Status**: Ready to execute starting Week 1

---

## Week 1-2: BLAS Level 1 Testing (54 Operations)

### Completed (4/54): AXPY Operations
- [x] `test_saxpy_basic.c` - Basic functionality ✅ (DONE in Week 1)
- [x] `test_saxpy_edge_cases.c` - Edge cases, strides, precision ✅ (DONE in Week 1)
- [x] `test_daxpy_basic.c` - Double-precision AXPY ✅ (DONE in Week 1)
- [x] `test_caxpy_basic.c` - Complex single AXPY ✅ (DONE in Week 1)
- [x] `test_zaxpy_basic.c` - Complex double AXPY ✅ (DONE in Week 1)

### Week 1 (Days 1-5): Scaling Operations
- [ ] `test_sscal_basic.c` - Basic x := α*x (Est: 2 hours)
  - [x] Template created in IMPLEMENTATION_SCHEDULE.md
  - [ ] Create `tests/level1/test_sscal_basic.c`
  - [ ] Test unit stride
  - [ ] Test stride=2, stride=3
  - [ ] Test alpha variations (0, 1, -1, 2.5, 1e-10, 1e10)
  - [ ] Test with negative values in x
  - [ ] Verify cross-backend consistency (Reference vs MKL vs OpenBLAS)
  
- [ ] `test_dscal_basic.c` - Double-precision SCAL (Est: 1 hour)
  - Template: Adapt from SSCAL with double precision
  - Test 5 key cases from SSCAL
  - Cross-backend validation
  
- [ ] `test_cscal_basic.c` - Complex single SCAL (Est: 1 hour)
  - Test with complex scalar: 1+2i, 0, i
  - Verify imaginary part multiplication
  - Cross-backend validation
  
- [ ] `test_zscal_basic.c` - Complex double SCAL (Est: 1 hour)
  - Same as CSCAL but double precision
  - Cross-backend validation

**Estimated Time Week 1**: 5 hours  
**Target Completion**: Friday 5pm

---

### Week 1 (Days 5-EOW): Copy Operations
- [ ] `test_scopy_basic.c` - Basic x → y copy (Est: 1.5 hours)
  - Create `tests/level1/test_scopy_basic.c`
  - Test unit stride
  - Test stride variations
  - Test overlapping copy (y := x where y and x overlap)
  - Verify data not modified (alpha=0 case)
  - Cross-backend validation
  
- [ ] `test_dcopy_basic.c` - Double-precision COPY (Est: 1 hour)
  - Adapt from SCOPY
  
- [ ] `test_ccopy_basic.c` - Complex single COPY (Est: 1 hour)
  - Verify complex values copied correctly
  
- [ ] `test_zcopy_basic.c` - Complex double COPY (Est: 1 hour)
  - Adapt from CCOPY

**Estimated Time (Days 5-7)**: 4.5 hours  
**Target Completion**: Saturday EOD or Sunday

---

### Week 2 (Days 1-3): Swap Operations
- [ ] `test_sswap_basic.c` - Basic swap (Est: 1.5 hours)
  - Create `tests/level1/test_sswap_basic.c`
  - Test that x and y exchange: x' = x, y' = y after swap
  - Test stride variations
  - Test overlapping swap (same array)
  - Verify no data loss
  - Cross-backend validation
  
- [ ] `test_dswap_basic.c` - Double-precision SWAP (Est: 1 hour)
- [ ] `test_cswap_basic.c` - Complex single SWAP (Est: 1 hour)
- [ ] `test_zswap_basic.c` - Complex double SWAP (Est: 1 hour)

**Estimated Time**: 4.5 hours  
**Target Completion**: Wednesday EOD

---

### Week 2 (Days 3-5): Dot Product Operations

#### Real Dot Products
- [ ] `test_sdot_basic.c` - Single precision dot product (Est: 2 hours)
  - Create `tests/level1/test_sdot_basic.c`
  - Test dot([1,2,3], [4,5,6]) = 32
  - Test with negative values
  - Test stride variations
  - **Kahan Summation**: Verify high precision with ill-conditioned vectors
    - Create vector where naive summation loses precision
    - Verify Kahan summation recovers it (example in docs)
  - Test with very large/small products that could overflow intermediate
  - Cross-backend validation
  - Cross-validate against DDOT (higher precision)
  
- [ ] `test_ddot_basic.c` - Double precision dot product (Est: 1.5 hours)
  - Adapt from SDOT with higher precision tolerance
  - Verify can recover precision lost in SDOT
  
- [ ] `test_sdsdot_basic.c` - Single with double accumulation (Est: 1.5 hours)
  - Test SDSDOT: single precision x,y with double accumulation
  - Verify more accurate than SDOT for ill-conditioned cases
  - Compare SDSDOT vs DDOT results

#### Complex Dot Products (Conjugate Variants)
- [ ] `test_cdotu_basic.c` - Complex dot (unconjugated) (Est: 2 hours)
  - Create `tests/level1/test_cdotu_basic.c`
  - Test: (1+i)·(2+i) = 2+3i (unconjugated)
  - Verify imaginary part handling
  - Test with purely real/imaginary components
  - Cross-backend validation
  
- [ ] `test_cdotc_basic.c` - Complex dot (conjugated) (Est: 2 hours)
  - Test: conj(1+i)·(2+i) = (1-i)·(2+i) = 1+3i
  - Verify conjugation of first vector
  - Compare CDOTU vs CDOTC results
  - Cross-backend validation
  
- [ ] `test_zdotu_basic.c` - Complex double unconjugated (Est: 1.5 hours)
- [ ] `test_zdotc_basic.c` - Complex double conjugated (Est: 1.5 hours)

**Estimated Time**: 12 hours  
**Target Completion**: Friday EOD

---

### Week 2 (Days 5-7): Norm and Sum Operations

- [ ] `test_snrm2_basic.c` - Single precision Euclidean norm (Est: 2 hours)
  - Create `tests/level1/test_snrm2_basic.c`
  - Test: ||[3, 4]|| = 5
  - Test with very large values (avoid overflow): ||[1e20, 1e20]||
  - Test with very small values (avoid underflow): ||[1e-20, 1e-20]||
  - Test edge case: ||[0, 0]|| = 0
  - Test negative values: ||[-3, -4]|| = 5
  - Verify against manual sqrt(dot(x, x))
  - Cross-backend validation
  
- [ ] `test_dnrm2_basic.c` - Double precision norm (Est: 1.5 hours)
- [ ] `test_cnrm2_basic.c` - Complex norm (returns real) (Est: 1.5 hours)
  - Verify norm of (3+4i) = 5.0 (not complex)
- [ ] `test_znrm2_basic.c` - Complex double norm (Est: 1.5 hours)

- [ ] `test_sasum_basic.c` - Single precision sum of absolute values (Est: 1.5 hours)
  - Create `tests/level1/test_sasum_basic.c`
  - Test: sum of |x_i|
  - Test: |-3| + |4| = 7
  - Test edge: |0| = 0
  - Cross-backend validation
  
- [ ] `test_dasum_basic.c` - Double precision ASUM (Est: 1 hour)
- [ ] `test_scasum_basic.c` - Complex real sum (Est: 1.5 hours)
  - Verify: sum of |Re(x)| + |Im(x)|
- [ ] `test_dzasum_basic.c` - Complex double real sum (Est: 1 hour)

**Estimated Time**: 11 hours  
**Target Completion**: Sunday EOD

---

### Week 2+: Index Operations & Rotations (Remaining 18/54)

**Backlog for completion in Week 2-3**:
- [ ] `test_isamax_basic.c` - Index of max absolute value (2 hours)
  - Test: argmax |x_i|
  - Verify returns 1-based index (BLAS convention)
  - Test stride variations
  - Cross-backend validation

- [ ] `test_idamax_basic.c`, `test_icamax_basic.c`, `test_izamax_basic.c` (1 hour each)

- [ ] `test_srotg_basic.c` - Givens rotation generator (2 hours)
  - Generate rotation for (a, b) → (c, s)
  
- [ ] `test_srot_basic.c` - Apply Givens rotation (2 hours)
  - Apply rotation to (x, y) vectors
  - Verify length preservation: ||(x', y')|| = ||(x, y)||
  
- [ ] `test_srotm_basic.c`, `test_srotmg_basic.c` - Modified Givens (3 hours each)

**Estimated Time**: 18 hours (spread across Week 2-3)

---

## Week 2-4: BLAS Level 2 Testing (90 Operations)

### Week 2 (Starting Mid-Week): BLAS L2 Test Template Setup

- [ ] Create test template hierarchy:
  ```
  tests/level2/
    ├── test_gemv.c          (General matrix-vector)
    ├── test_gbmv.c          (Banded)
    ├── test_ger.c, geru.c   (Rank-1 updates)
    ├── test_symv.c          (Symmetric)
    ├── test_hemv.c          (Hermitian)
    ├── test_syr.c, syr2.c   (Symmetric rank-1/2)
    ├── test_spr.c, spr2.c   (Packed symmetric)
    ├── test_trmv.c          (Triangular matrix-vector)
    ├── test_trsv.c          (Triangular solve)
    ├── ... (24 more test files)
  ```
  - Est: 4 hours (create all 30 test file stubs with headers)

---

### Week 3: General Matrix-Vector (14 operations)

- [ ] `test_sgemv_basic.c` - Single precision GEMV (Est: 3 hours)
  - Template provided in DETAILED_TESTING_SPECIFICATION.md
  - Test: y := 1.0*A*x + 0.0*y
  - Test: y := 2.5*A*x + 1.5*y (scaling)
  - Test transpose variants (N, T for real; N, T, C for complex)
  - Test layout variants (col-major, row-major)
  - Test stride variations
  - Test large matrices (1000x1000)
  - Cross-backend validation (vs MKL, OpenBLAS)
  - Est: 3 hours
  
- [ ] `test_dgemv_basic.c` - Double precision GEMV (Est: 2 hours)
  - Adapt from SGEMV
  - Test with ill-conditioned matrices (Hilbert)
  
- [ ] `test_cgemv_basic.c` - Complex single GEMV (Est: 2 hours)
  - Test conjugate transpose option
  
- [ ] `test_zgemv_basic.c` - Complex double GEMV (Est: 2 hours)

- [ ] `test_sgbmv_basic.c` - Single banded GEMV (Est: 2 hours)
  - Test with banded matrix (3×3 with bandwidth 1)
  - Verify against full GEMV with zeros
  
- [ ] `test_dgbmv_basic.c`, `test_cgbmv_basic.c`, `test_zgbmv_basic.c` (1.5 hours each)

- [ ] `test_sger_basic.c` - Rank-1 update: A := α*x*y^T + A (Est: 2 hours)
  - Test: A := 1.0*[1; 2]*[3, 4] + 0*A
  - Expected: [[3, 4], [6, 8]]
  - Cross-backend validation
  
- [ ] `test_sgeru_basic.c`, `test_sgerc_basic.c` - Unconjugated/conjugated (1.5 hours each)

**Estimated Time**: 20 hours  
**Target Completion**: Friday EOD

---

### Week 3-4: Symmetric/Hermitian (26 operations)

- [ ] `test_ssymv_basic.c` - Symmetric matrix-vector (Est: 2 hours)
  - Test: y := α*A*x + β*y where A is symmetric
  - Generate symmetric matrix: A = [[1, 2], [2, 3]]
  - Verify reduction in computation vs GEMV
  
- [ ] `test_chemv_basic.c` - Hermitian matrix-vector (Est: 2 hours)
  - Test: y := α*A*x + β*y where A is Hermitian (A^H = A)
  - Generate: A = [[1, 2+i], [2-i, 3]] (diagonal is real)
  
- [ ] `test_ssyr_basic.c` - Symmetric rank-1: A := α*x*x^T + A (Est: 2 hours)
  - Test: A := 2.0*[1; 2]*[1, 2] + A
  - Expected increase in A's diagonal
  
- [ ] `test_cher_basic.c` - Hermitian rank-1 (Est: 2 hours)
  - Test with complex x: conj handled properly
  
- [ ] `test_ssyr2_basic.c`, `test_cher2_basic.c` - Rank-2 updates (2 hours each)
- [ ] `test_ssbmv_basic.c` through `test_chpmv_basic.c` - Banded/packed variants (1.5 hours each)

**Estimated Time**: 26 hours  
**Target Completion**: Friday (Week 4)

---

### Week 4: Triangular (24 operations)

- [ ] `test_strmv_basic.c` - Triangular matrix-vector (Est: 2 hours)
  - Test: y := op(A)*x where A is triangular
  - Use lower triangular: [[1, 0], [2, 3]]
  - Test upper triangular
  - Test with unit diagonal
  
- [ ] `test_strsv_basic.c` - Triangular solve (Est: 2.5 hours)
  - Solve: A*x = b where A is triangular
  - Generate: A = [[2, 0], [1, 3]], b = [2, 4], expect x = [1, 1]
  - Test upper triangular
  - Test with unit diagonal
  - Cross-backend validation
  
- [ ] Banded triangular `test_stbmv.c`, `test_stbsv.c` (2 hours each)
- [ ] Packed triangular `test_stpmv.c`, `test_stpsv.c` (2 hours each)
- [ ] Repeat for D/C/Z precisions (1.5 hours each)

**Estimated Time**: 24 hours  
**Target Completion**: Friday EOD

**BLAS Level 2 Total**: 70 hours over 2+ weeks  
**Target Completion**: Mid-Week 4

---

## Week 5-6: BLAS Level 3 Testing (30 Operations)

### Week 5: GEMM and Variants (4 operations)

- [ ] `test_sgemm_basic.c` - Single precision GEMM (Est: 4 hours)
  - Template provided in DETAILED_TESTING_SPECIFICATION.md
  - Test: C := 1.0*A*B + 0.0*C (basic)
  - Test: C := 2.5*A*B + 1.5*C (scaling)
  - Test: Transpose variants (NN, TN, NT, TT)
  - Test: Large matrices (100x100, 1000x1000)
  - Test: **Ill-conditioned matrices** (Hilbert)
  - Test: **Unified implementation** (fb_gemm_unified vs sgemm)
  - Cross-backend validation (vs MKL, OpenBLAS, BLIS)
  - Performance measurement (target: 10 GFLOP/s reference)
  - Est: 4 hours
  
- [ ] `test_dgemm_basic.c` - Double precision GEMM (Est: 3 hours)
  - Adapt from SGEMM with higher precision tolerance
  - Verify against reference SGEMM results
  
- [ ] `test_cgemm_basic.c` - Complex single GEMM (Est: 3 hours)
  - Test conjugate transpose option
  
- [ ] `test_zgemm_basic.c` - Complex double GEMM (Est: 3 hours)

**Estimated Time**: 13 hours  
**Target Completion**: Wednesday

---

### Week 5: Symmetric/Hermitian/Triangular (26 operations)

- [ ] `test_ssymm_basic.c` - Symmetric matrix multiply (Est: 2 hours)
  - C := α*A*B + β*C where A is symmetric
  - Verify symmetry preservation where applicable
  
- [ ] `test_chemm_basic.c` - Hermitian matrix multiply (Est: 2 hours)

- [ ] `test_ssyrk_basic.c` - Symmetric rank-k update (Est: 2 hours)
  - C := α*A*A^T + β*C (generates symmetric result)
  - Verify C is symmetric
  
- [ ] `test_cherk_basic.c` - Hermitian rank-k update (Est: 2 hours)

- [ ] `test_ssyr2k_basic.c`, `test_cher2k_basic.c` - Rank-2k updates (2 hours each)

- [ ] `test_strmm_basic.c` - Triangular matrix multiply (Est: 2 hours)
  - B := α*op(A)*B where A is triangular
  
- [ ] `test_strsm_basic.c` - Triangular solve (Est: 2.5 hours)
  - Solve: op(A)*X = α*B where A is triangular
  - Verify inverse relationship: A*X = B
  - Cross-backend validation

- [ ] Repeat all for D/C/Z precisions (1.5 hours each for other precisions)

**Estimated Time**: 26 hours  
**Target Completion**: Friday (Week 6)

**BLAS Level 3 Total**: 39 hours over 2 weeks  
**BLAS COMPLETE**: End of Week 6  
**BLAS TOTAL**: 174 operations tested, < 2 ULP error confirmed

---

## Week 7+: LAPACK Testing (1488 Operations)

### Week 7: LAPACK Linear System Solvers (24 operations)

- [ ] `test_sgesv_basic.c` - General linear system solver (Est: 4 hours)
  - Solve Ax = b
  - Test: [[2, 1], [1, 3]] * x = [1, 2], expect x ≈ [0.2, 0.6]
  - Test ill-conditioned system (Hilbert matrix)
  - Test multiple RHS (factor once, solve many)
  - Cross-backend validation
  
- [ ] `test_sgesvx_basic.c` - Expert driver with error bounds (Est: 3 hours)
  - Also provides equilibration, condition estimate
  
- [ ] `test_sgesv_batch.c` - Batch GESV (Est: 2 hours)
  - Multiple systems simultaneously
  
- [ ] `test_sposv_basic.c` - Symmetric positive definite (Est: 3 hours)
  - Solve Ax = b where A is SPD
  - Uses Cholesky factorization
  - Test with correlation matrix (guaranteed SPD)
  
- [ ] Similar tests for other GESV variants (GBSV, GTSV, POSVX, PPSV, PBSV, PTSV, SYSV, HESV)

**Estimated Time**: 24 hours  
**Target Completion**: Friday

---

### Weeks 8-9: LAPACK Factorizations & Eigenvalue (100 operations)

- [ ] `test_sgetrf_basic.c` - LU factorization (Est: 3 hours)
  - LU = [[2, 1], [1, 3]]
  - Verify: LU reconstructs A (within tolerance)
  
- [ ] `test_spotrf_basic.c` - Cholesky factorization (Est: 2 hours)
  - LL^T = A where A is SPD
  
- [ ] `test_ssytrf_basic.c` - Symmetric indefinite factorization (Est: 3 hours)

- [ ] `test_sgeqrf_basic.c` - QR factorization (Est: 3 hours)
  - Verify: Q is orthogonal (Q^T Q = I)
  - Verify: R is upper triangular
  - Verify: QR reconstructs A
  
- [ ] `test_ssyev_basic.c` - Symmetric eigenvalue problem (Est: 4 hours)
  - Solve: A*v = λ*v
  - Test with known eigenvalues (diagonal matrix)
  - Verify: eigenvalues are real
  - Verify: eigenvectors are orthogonal
  
- [ ] `test_sgeev_basic.c` - General eigenvalue problem (Est: 4 hours)
  - May have complex eigenvalues
  - Verify: A*v = λ*v
  
- [ ] `test_sgesvd_basic.c` - Singular value decomposition (Est: 4 hours)
  - SVD: U*Σ*V^T = A
  - Verify: U, V are orthogonal
  - Verify: Σ is diagonal with singular values
  - Verify: Reconstruction
  - Test with rank-deficient matrix

**Estimated Time**: 28+ hours  
**Target Completion**: Early Week 9

---

### Ongoing (Weeks 9-10+): LAPACK Auxiliary & Extensions

**Lower Priority** (Test after core LAPACK verified):
- [ ] Matrix norms (LANGE, LANSY, LANHE, etc.) - 10 operations
- [ ] Householder operations (LARFG, LARF, LARFT) - 8 operations
- [ ] Condition number estimation (GECON, POCON) - 6 operations
- [ ] Solution refinement (GERFS, PORFS) - 6 operations
- [ ] Matrix scaling/equilibration (GEEQU, LASCL) - 8 operations

**Estimated Time**: 38 hours (lower priority)

---

## Test Execution Timeline

| Week      | Component                     | Operations | Est Hours | Status                     |
| --------- | ----------------------------- | ---------- | --------- | -------------------------- |
| 1-2       | BLAS L1                       | 54         | 30        | ⏳ Starting                 |
| 2-4       | BLAS L2                       | 90         | 70        | ⏳ Starting Week 2          |
| 5-6       | BLAS L3                       | 30         | 39        | ⏳ Starting Week 5          |
| 7         | LAPACK Solvers                | 24         | 24        | ⏳ Starting Week 7          |
| 8-9       | LAPACK Factorization/Eigen    | 100        | 28        | ⏳ Starting Week 8          |
| 10+       | LAPACK Auxiliary              | 1290       | 100+      | ⏳ Starting Week 10         |
| 10+       | Extensions (Sparse, FFT, etc) | 1175       | 200+      | ⏳ Phase 2                  |
| **TOTAL** | **BLAS+LAPACK**               | **1662**   | **291**   | **35-40 weeks (1 person)** |

---

## Success Criteria Checklist

### Per-Operation Test Completion
- [x] Operation implemented in reference backend
- [ ] Unit test created with ≥5 test cases
- [ ] Edge cases tested (zero, very large, very small)
- [ ] All precision variants tested (S/D/C/Z as applicable)
- [ ] Stride variations tested
- [ ] Cross-backend validation (Reference vs ≥2 other backends)
- [ ] Performance baseline recorded
- [ ] 100% test pass rate

### Phase Completion
- [ ] **BLAS L1** (Week 2): 54 ops, < 1e-5 (SP) / < 1e-14 (DP) error
- [ ] **BLAS L2** (Week 4): 90 ops, < 1e-5 (SP) / < 1e-14 (DP) error, cross-backend validated
- [ ] **BLAS L3** (Week 6): 30 ops, < 1e-5 (SP) error, unified implementation verified
- [ ] **LAPACK Core** (Week 9): 124 ops (GESV, POSV, GELS families), < 1e-5 error
- [ ] **Complete Phase 1** (Week 10): 1662 ops, all tests passing, v1.0 ready

### Metrics to Track
- Tests created: ___/1662
- Tests passing: ___/1662
- Cross-backend failures: ___
- ULP violations: ___
- Performance regressions: ___

---

## How to Use This Checklist

1. **Each Week**: Copy the week's task list to a weekly TODO
2. **Each Operation**: 
   - [ ] Create `.c` test file
   - [ ] Add 5+ test functions
   - [ ] Run against reference backend
   - [ ] Run against MKL/OpenBLAS/BLIS (if available)
   - [ ] Record any tolerance adjustments
   - [ ] Check off ✅
3. **End of Week**: Summarize test pass rate, failures, performance
4. **Cross-Backend**: Use `compare_backends.py` tool (see DETAILED_TESTING_SPECIFICATION.md)


