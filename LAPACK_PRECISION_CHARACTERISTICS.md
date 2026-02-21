# LAPACK Precision Requirements & Characteristics

**Document Type**: Technical Reference  
**Status**: Phase 0 Day 2 Foundation  
**Purpose**: Guide precision dispatch decisions for LAPACK operations

---

## Table of Contents
1. [Precision Requirements by Operation Category](#precision-requirements-by-operation-category)
2. [Numerical Stability Analysis](#numerical-stability-analysis)
3. [Precision Overhead Analysis](#precision-overhead-analysis)
4. [Recommended Precision Levels](#recommended-precision-levels)
5. [Error Analysis Framework](#error-analysis-framework)

---

## Precision Requirements by Operation Category

### 1. Linear System Solving (GETRF/GETRS)

**Operations**: `GETRF` (LU), `GETRS` (solve), `GECON` (condition), `GESV` (combined)

**Precision Criticality**: ⚠️⚠️⚠️ **VERY HIGH**

#### Why Precision Matters

**Problem**: LU factorization is NOT backward stable for all matrices
- **Backward error**: O(ε κ(A)) where κ(A) = condition number
- **Forward error**: O(ε κ(A)²) in system solution
- **For ill-conditioned systems**: Even small perturbations → large solution errors

**Example - Hilbert Matrix H_10 (κ ≈ 10^13)**
```
IEEE 754 double (ε ≈ 2.22e-16):
  Forward error ~ 2.22e-16 × (10^13)² = 2.22e-10

MPFR 256-bit (ε ≈ 2e-77):
  Forward error ~ 2e-77 × (10^13)² = 2e-51

Improvement: ~10^41× better accuracy!
```

#### When Precision Helps Most
- **Condition number > 10^10**: Precision becomes critical
- **Hilbert matrices**: κ = 10^5 to 10^30 depending on size
- **Vandermonde matrices**: κ exponential in problem size
- **Systems from numerical differentiation**: Often κ > 10^15

#### Backward Stability vs Iterative Refinement

| Approach                 | Precision Used                   | When Effective    | Overhead |
| ------------------------ | -------------------------------- | ----------------- | -------- |
| **IEEE Double**          | FP64 (ε ≈ 2e-16)                 | κ < 10^6          | Baseline |
| **Iterative Refinement** | FP64 compute, FP80/128 residuals | 10^6 < κ < 10^10  | 2-3×     |
| **MPFR 128-bit**         | 128-bit (ε ≈ 1.9e-39)            | 10^10 < κ < 10^20 | 10-50×   |
| **MPFR 256-bit**         | 256-bit (ε ≈ 2e-77)              | κ > 10^20         | 50-200×  |

#### Recommendation for Phase 0

**Default**: IEEE 754 double (backward stable for κ < 10^10)

**With Precision Dispatch**:
```c
fb_getrf_auto_precision(int m, int n, double* a, int lda, 
                        int* ipiv, double* est_cond) {
    // Estimate condition number
    double kappa = fb_lapack_gecon(a, lda, n);
    
    if (kappa < 1e6) {
        // Use IEEE double
        return fb_getrf_double(m, n, a, lda, ipiv);
    } else if (kappa < 1e10) {
        // Use iterative refinement
        return fb_getrf_refined(m, n, a, lda, ipiv);
    } else {
        // Use arbitrary precision
        return fb_getrf_mpfr(m, n, a, lda, ipiv);
    }
}
```

---

### 2. QR Factorization (GEQRF/ORGQR)

**Operations**: `GEQRF` (QR), `ORGQR` (generate Q), `GELS` (least squares), `GELSY` (rank-revealing)

**Precision Criticality**: ⚠️⚠️ **HIGH** (less than LU, more than eigenvalue)

#### Why Precision Matters

**Key Property**: QR is **column-wise backward stable**
- **Householder reflections** have small backward error
- **BUT**: Q may not be orthogonal after many reflections (loss of orthogonality)
- **Practical concern**: For wide matrices (n >> m), accumulated errors accumulate

**Example - 1000×50 Least Squares Problem**
```
IEEE 754: Q computed with error ~50 × ε → not fully orthogonal
          ||Q^T Q - I||_F ~ 50 × 2.22e-16 ≈ 1e-14

MPFR 128-bit: ||Q^T Q - I||_F ~ 50 × 1.9e-39 ≈ 1e-37
              (Essentially perfect orthogonality)
```

#### When Precision Helps
- **Tall-thin matrices**: m >> n (m = 10000, n = 50)
- **Rank-deficient systems**: Requires careful column selection
- **Least squares with ill-conditioning**: When normal equations (A^T A x = A^T b) is used as alternative

#### Recommendation for Phase 0

**Default**: IEEE 754 double (backward stable property)

**Use Arbitrary Precision When**:
- Solving rank-deficient problems (loss of orthogonality matters)
- Very tall-thin matrices (accumulated errors significant)
- Condition of A^T A > 10^10 (indicates ill-posed least squares)

---

### 3. Eigenvalue Problems (SYEV, HEEV, GEEV)

**Operations**: `SYEV`, `HEEV`, `GEEV`, `SYEVD`, `GEEVD` (divide-and-conquer), `SYEVR` (RRR)

**Precision Criticality**: ⚠️⚠️ **HIGH** (different reason than above)

#### Why Precision Matters

**Symmetric eigenvalue problem**: Use tridiagonal reduction → bisection/QR

**Error propagation**:
1. **Tridiagonal reduction**: Backward stable (Householder)
2. **QR iteration for eigenvalues**: Backward stable
3. **BUT**: Eigenvector computation highly sensitive
   - If λ_i ≈ λ_{i+1} (clustered), eigenvector error large
   - Requires solving (A - λI)v = 0 → ill-conditioned!

**Example - Matrix with Clustered Eigenvalues**
```
Matrix A with eigenvalues: 1.0, 1.0 + 1e-12, 1.0 + 2e-12

IEEE 754: 
  Eigenvalue error: ~ 2e-16 (OK)
  Eigenvector error: ~ 1e-12 / 2.22e-16 = 1e4× (LARGE!)

MPFR 128-bit:
  Eigenvalue error: ~ 2e-39 (excellent)
  Eigenvector error: ~ 1e-12 / 1.9e-39 = 1e27× (still large, but separated)
```

#### When Precision Helps
- **Clustered eigenvalues**: Common in:
  - Repeated eigenvalues (e.g., rotation matrices)
  - Nearly-repeated eigenvalues from discretized PDEs
  - Graphs with spectral clustering
- **Generalized eigenvalue problems**: A v = λ B v (condition dependent on κ(B))
- **SVD with near-singular values**: Singular values close together → eigenvector sensitivity

#### Recommendation for Phase 0

**Default**: IEEE 754 double with GEEVR (RRR algorithm, good default)

**Use Arbitrary Precision When**:
- Looking for small eigenvector perturbations
- Condition number of B > 10^10 (for generalized problems)
- Clustering of eigenvalues in range of problem conditioning

---

### 4. Singular Value Decomposition (GESVD, GESDD)

**Operations**: `GESVD`, `GESDD`, `GEBRD` (bidiagonal reduction), `BDSQR` (SVD of bidiagonal)

**Precision Criticality**: ⚠️⚠️ **HIGH** (similar to eigenvalues)

#### Why Precision Matters

**SVD Error Sources**:
1. **Bidiagonal reduction**: Backward stable (Householder) ✓
2. **Bidiagonal SVD**: QR or D&C → backward stable ✓
3. **Left/right singular vector computation**: Sensitive to clustered singular values

**Similar to eigenvalue case**:
- If σ_i ≈ σ_{i+1}, computing corresponding singular vectors requires solving singular problems
- Loss of orthogonality in U and V matrices

**Example - Truncated SVD (low-rank approximation)**
```
For low-rank structure with small singular values:

IEEE 754: Separation between σ_k and σ_{k+1} lost to rounding
          U, V not fully orthogonal

MPFR 128-bit: Cleaner separation → better low-rank structure
```

#### When Precision Helps
- **Truncated SVD/PCA**: Need accurate singular vector selection
- **Pseudoinverse computation**: Requires careful treatment of small singular values
- **Rank estimation**: Singular value gaps indicate true rank

#### Recommendation for Phase 0

**Default**: IEEE 754 double with GESDD (divide-and-conquer, better numerical properties)

**Use Arbitrary Precision When**:
- Computing full rank or near-full-rank approximations
- Singular values span wide range (e.g., σ_1/σ_n > 10^12)

---

### 5. Cholesky Factorization (POTRF)

**Operations**: `POTRF` (factor), `POTRS` (solve), `POTRI` (invert)

**Precision Criticality**: ⚠️ **MEDIUM-HIGH** (but different structure)

#### Why Precision Matters

**Cholesky Property**: Backward stable for positive definite matrices
- Error: O(ε κ(A)) same as LU, but **symmetric structure helps**
- Better numerical properties than general LU

**BUT**: When does it fail?
- Matrix nearly singular (κ → ∞)
- Nearly indefinite (smallest eigenvalue near numerical zero)
- Ill-conditioned scaling

**Example - SPD Matrix with Large Condition Number**
```
Matrix A with κ ≈ 10^14:

IEEE 754: L L^T computed with backward error O(ε κ(A)) ≈ 2e-16 × 10^14 = 2e-2
          This means L factors can be off by several percent!

MPFR 128-bit: Error ≈ 1.9e-39 × 10^14 = 1.9e-25
              Essentially perfect factorization
```

#### When Precision Helps
- **Nearly indefinite matrices**: Matrix barely positive definite
- **Large condition numbers**: κ(A) > 10^12
- **Iterative refinement failing**: When IEEE double iterative refinement stalls

#### Recommendation for Phase 0

**Default**: IEEE 754 double (backward stable property protects against most problems)

**Use Arbitrary Precision When**:
- POTRF reports near-singularity (info > 0 with small pivot)
- Condition number estimate κ > 10^10

---

### 6. Orthogonal/Unitary Operations (ORGQR, ORMQR, ORGHR, etc.)

**Operations**: `ORGQR`, `ORMQR`, `ORGHR`, `ORMHR`, etc.

**Precision Criticality**: ⚠️ **MEDIUM**

#### Why Precision Matters

**Structure**: These operations **apply** saved Householder reflections

**Error Concerns**:
1. Loss of orthogonality if reflections applied naively
2. Accumulation of rounding errors across many operations
3. Important for computing eigenvectors/left-right singular vectors

**When Matters**:
- Long chains of operations (> 100 transformations)
- Subsequent operations dependent on orthogonality (e.g., solving with Q factors)

#### Recommendation for Phase 0

**Default**: IEEE 754 double (backward stable application of reflections)

**Use Arbitrary Precision When**:
- Computing eigenvectors/singular vectors (already covered above)
- Matrix dimension very large (m, n > 1000)

---

### 7. Auxiliary Operations (GECON, GERFS, SYCON, SYRFS)

**Operations**: Condition number estimation, matrix refinement

**Precision Criticality**: ⚠️⚠️ **MEDIUM-HIGH** (indirect)

#### Why Precision Matters

**GECON** (condition number):
- Estimates κ(A) for error bounds
- Uses backward error norms
- If κ(A) > 10^15, **precision of GECON itself becomes issue**

**GERFS/SYRFS** (iterative refinement):
- Improves solution accuracy by iterating
- Residual norm = ||Ax - b|| measured in **different precision**
- Higher precision residual can identify room for improvement

#### Recommendation for Phase 0

**Default**: IEEE 754 double

**Use Arbitrary Precision for**:
- Computing residuals in iterative refinement (go to 128-bit MPFR)
- Condition number estimation when κ̂ → limits of FP64

---

## Numerical Stability Analysis

### Backward Error Framework

For solving Ax = b via LU factorization:
- **Backward error**: ||ΔA|| = O(ε κ(A) ||A||)
- **Forward error**: ||Δx|| = O(ε κ(A)² ||A|| ||x||)

| Precision       | ε     | κ_limit for FE < 0.1% |
| --------------- | ----- | --------------------- |
| FP32            | 6e-8  | κ ≈ 10^3              |
| FP64            | 2e-16 | κ ≈ 10^8              |
| FP80 (extended) | 5e-19 | κ ≈ 10^9              |
| MPFR 128-bit    | 2e-39 | κ ≈ 10^19             |
| MPFR 256-bit    | 2e-77 | κ ≈ 10^38             |

### Conclusion

**Use IEEE 754 double** when κ(A) < 10^8  
**Use MPFR 128-bit** when 10^8 < κ(A) < 10^20  
**Use MPFR 256-bit** when κ(A) > 10^20

---

## Precision Overhead Analysis

### Computational Cost Multipliers

| Operation               | IEEE 64 | MPFR 128-bit | MPFR 256-bit |
| ----------------------- | ------- | ------------ | ------------ |
| **Floating point add**  | 1×      | ~50-100×     | ~200-400×    |
| **Floating point mult** | 1×      | ~100-200×    | ~400-800×    |
| **GETRF (1000×1000)**   | 1×      | ~50×         | ~150×        |
| **GESVD (1000×1000)**   | 1×      | ~60×         | ~180×        |
| **SYEV (1000×1000)**    | 1×      | ~40×         | ~120×        |

### Memory Usage

| Precision    | Storage per element | Growth |
| ------------ | ------------------- | ------ |
| IEEE 64      | 8 bytes             | 1×     |
| MPFR 128-bit | 48 bytes            | 6×     |
| MPFR 256-bit | 96 bytes            | 12×    |

**Implication**: MPFR 256-bit on 1000×1000 matrix = ~96 MB vs 8 MB

---

## Recommended Precision Levels

### Tier 1 (Implement in Phase 0 Day 2)

| Operation | Default | Recommended Precision Level                                         |
| --------- | ------- | ------------------------------------------------------------------- |
| **GETRF** | IEEE 64 | Auto-select: IEEE64 (κ<1e6), MPFR128 (1e6<κ<1e12), MPFR256 (κ>1e12) |
| **GETRS** | IEEE 64 | Same as GETRF context                                               |
| **POTRF** | IEEE 64 | MPFR128 if κ > 1e10                                                 |
| **GEQRF** | IEEE 64 | MPFR128 for tall-thin matrices (m>>n)                               |
| **GESVD** | IEEE 64 | MPFR128 if singular value spread > 1e12                             |
| **SYEV**  | IEEE 64 | MPFR128 for clustered eigenvalues                                   |
| **GEEV**  | IEEE 64 | MPFR128 if searching for eigenvectors of clustered λ                |
| **GESV**  | IEEE 64 | Auto-select based on condition estimate                             |

### Tier 2 (Phase 1 and beyond)

Iterative refinement for intermediate operations, mixed-precision strategies

---

## Error Analysis Framework

### Test Protocol for Each Operation

```c
// Standard test harness
typedef struct {
    int matrix_size;
    double condition_number;
    const char* matrix_type;  // "random", "hilbert", "vandermonde", etc.
} LapackTestCase;

// For each operation:
1. Create test matrix with known properties
2. Solve with IEEE 754 double
3. Solve with MPFR (128-bit or 256-bit)
4. Compare results:
   - Relative error in solution
   - Loss of orthogonality (for QR/SVD)
   - Eigenvalue separation (for EV solvers)
   - Backward error norm
5. Document: "MPFR × faster for this problem class"
```

### Test Matrices for Validation

| Matrix Class                                    | Properties               | Condition Number | When Used               |
| ----------------------------------------------- | ------------------------ | ---------------- | ----------------------- |
| **Random (Gaussian entries)**                   | Generic                  | O(1) to O(100)   | Baseline                |
| **Hilbert**                                     | Dense ill-condition      | n^3 to n^4       | Precision effect        |
| **Vandermonde**                                 | Polynomial interpolation | Exponential in n | Extreme ill-condition   |
| **Tridiagonal**                                 | Common structure         | O(1) to O(n^2)   | Specialized solver test |
| **Toeplitz**                                    | Signal processing        | Variable         | Application-specific    |
| **Symmetric positive definite with clustering** | Repeated λ               | Various          | Eigenvalue clustering   |

---

## Implementation Checklist for Phase 0 Day 2

### Documentation
- [x] Precision requirements by category
- [x] Numerical stability analysis
- [x] Overhead analysis
- [ ] Test protocol document

### Code Integration
- [ ] Auto-precision selection for GETRF/GETRS
- [ ] Iterative refinement wrapper
- [ ] MPFR backend stubs for Tier 1 ops
- [ ] Build system integration

### Testing
- [ ] Test matrices (random, Hilbert, Vandermonde)
- [ ] Precision comparison tests for each Tier 1 op
- [ ] Orthogonality/loss tests
- [ ] Eigenvalue clustering tests
- [ ] SVD singular value gap tests

### Validation
- [ ] IEEE 754 tests passing
- [ ] MPFR tests showing improvement
- [ ] Performance overhead documented
- [ ] Memory usage measured

---

**Next Step**: Use this framework to guide Tier 1 operation selection for Phase 0 Day 2

