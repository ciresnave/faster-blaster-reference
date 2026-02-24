# faster-blaster-reference: Precision Guarantees

This document is the authoritative statement of what faster-blaster-reference claims to
guarantee for each operation family, which algorithm strategy achieves those guarantees,
and what the oracle ceiling is for faster-blaster's judge when certifying other backends.

**Status**: Initial framework. Per-operation entries marked `[MEASURE]` require empirical
confirmation once representative test matrices are available. Entries marked `[KNOWN]` are
derived from established floating-point error analysis and the observed algorithm strategy.

---

## 1. Foundations

### 1.1 IEEE 754 machine epsilon by type

| Type                  | Machine epsilon (eps)   | ~Decimal digits |
|-----------------------|-------------------------|-----------------|
| `float` (FP32)        | 1.19 × 10⁻⁷             | ~7              |
| `double` (FP64)       | 2.22 × 10⁻¹⁶            | ~15–16          |
| `float _Complex`      | Same as `float`         | ~7              |
| `double _Complex`     | Same as `double`        | ~15–16          |

These are the theoretical ceilings. What the reference achieves per operation depends on the
algorithm. See Section 2 for per-family guarantees.

### 1.2 What "P guaranteed digits" means here

**P guaranteed digits** means: on any valid input that is not ill-conditioned, the relative
error of the reference output satisfies

$$\frac{\|X - X^*\|}{\|X^*\|} \leq \text{few} \times 10^{-P}$$

where `few` is a small constant (typically 1–10) and $X^*$ denotes the mathematically exact
result. "Valid input" excludes NaN/Inf inputs, inputs that violate documented preconditions
(e.g., non-positive-definite matrix for Cholesky), and deliberate pathological constructions
targeting catastrophic cancellation.

### 1.3 The oracle ceiling rule for the judge

The judge in faster-blaster can only certify a candidate to at most `P - margin` digits,
where `margin` is at least 2. If a developer requests more digits than that ceiling, the
router must either:

- Select the reference itself (guaranteed at P), or
- Report that the requested precision cannot be certified for this operation/precision
  combination.

The `max_certifiable_digits` columns in the tables below directly populate the
`fb_op_judge_meta_t.max_certifiable_digits_f32` and `max_certifiable_digits_f64` fields in
the judge metadata table.

### 1.4 Conditioning and achievable digits for solves/factorizations

For any operation where the result depends on a matrix condition number κ(A), the
**achievable** digits are bounded by:

$$d_{\text{achievable}} \approx P_{\text{type}} - \lfloor\log_{10}(\kappa)\rfloor$$

This is not a deficiency in the reference — it is a mathematical limit of the problem. The
judge must estimate κ(A) for each test case in the corpus and annotate it so the router
can distinguish "implementation error" from "ill-conditioned problem."

---

## 2. Per-Family Guarantees

### 2.1 BLAS Level 1 — Scalar reductions (dot, sum, asum)

**Operations**: `sdot`, `ddot`, `cdotc`, `cdotu`, `zdotc`, `zdotu`, `sasum`, `dasum`,
`scasum`, `dzasum`, and extension sum operations.

**Algorithm**: Kahan compensated summation. Each product `x[i]*y[i]` is accumulated with
a running compensation term that captures the lost low-order bits.

**Error bound** [KNOWN]:

Kahan summation reduces the accumulated error from $O(n \cdot \varepsilon)$ (naive) to
$O(\varepsilon^2 \cdot n)$ (Kahan). For any practical n:

- FP64, n ≤ 10⁸: error ≤ 2 × 10⁻¹⁵ relative → ~14–15 guaranteed digits
- FP32, n ≤ 10⁶: error ≤ 4 × 10⁻⁶ relative → ~6 guaranteed digits

| Metric                    | FP32 | FP64 |
|---------------------------|------|------|
| Guaranteed digits (P)     | 6    | 14   |
| max_certifiable_digits    | 5    | 12   |

**Caveats**: Inputs with large dynamic range (many orders of magnitude between elements)
can trigger cancellation that Kahan does not fully suppress. This is a property of the
mathematical problem, not an algorithm deficiency.

---

### 2.2 BLAS Level 1 — Euclidean norms (nrm2)

**Operations**: `snrm2`, `dnrm2`, `scnrm2`, `dznrm2`.

**Algorithm**: Scaled accumulation (online scaling to avoid overflow/underflow). At each
step, the scale is updated to the running maximum absolute value, and the sum of squares
is maintained in scaled form. This is equivalent to Blue's algorithm in behavior.

**Error bound** [KNOWN]:

Relative error ≤ $\frac{1}{2}\varepsilon\sqrt{n}$ for the two-pass equivalent. For n ≤ 10⁶:

- FP64: ≤ 1.1 × 10⁻¹³ relative → ~12–13 guaranteed digits
- FP32: ≤ 5.9 × 10⁻⁵ relative → ~5 guaranteed digits (sqrt amplifies FP32 error)

| Metric                    | FP32 | FP64 |
|---------------------------|------|------|
| Guaranteed digits (P)     | 5    | 12   |
| max_certifiable_digits    | 4    | 10   |

**Note**: FP32 norms are meaningfully weaker than FP32 dot products due to the sqrt step.
The judge should use separate `max_certifiable_digits` for norm ops vs dot ops even within
Level 1.

---

### 2.3 BLAS Level 1 — Index operations (amax, amin)

**Operations**: `isamax`, `idamax`, `icamax`, `izamax`, and extension argmin operations.

**Algorithm**: Linear scan, returning 1-based index of first occurrence of the maximum
absolute value.

**Uniqueness**: Output is **not unique** when two or more elements tie at the maximum.
Different implementations may return different indices in the tie case.

**Judge policy** [KNOWN]: The judge for these operations uses `FB_JUDGE_INDEX` archetype.
The tie-breaking rule is: the reference returns the **first** (lowest index) occurrence.
Candidates are scored as follows:

- Returns same index as reference → full score (15 digits conceptually, it's exact)
- Returns a different index whose value equals the reference maximum within eps → partial
  score (depends on how many digits of the maximum value agree)
- Returns a genuinely wrong index → 0 digits

| Metric                    | FP32 | FP64 |
|---------------------------|------|------|
| Guaranteed digits (P)     | N/A — discrete output: correct or wrong |
| max_certifiable_digits    | N/A  | N/A  |

---

### 2.4 BLAS Level 1 — Element-wise operations (axpy, scal, copy, rot, swap)

**Operations**: `saxpy`, `daxpy`, `caxpy`, `zaxpy`, `sscal`, `dscal`, etc.

**Algorithm**: Straightforward element-wise arithmetic. Each output element is computed
independently with no accumulation across elements.

**Error bound** [KNOWN]:

Each output element has at most 0.5 ulp error (one correctly-rounded floating-point
operation). The relative error per element is bounded by eps/2.

- FP64: ≤ 1.11 × 10⁻¹⁶ relative per element → ~15–16 guaranteed digits
- FP32: ≤ 5.96 × 10⁻⁸ relative per element → ~7 guaranteed digits

| Metric                    | FP32 | FP64 |
|---------------------------|------|------|
| Guaranteed digits (P)     | 7    | 15   |
| max_certifiable_digits    | 6    | 13   |

---

### 2.5 BLAS Level 2 — Matrix-vector products (gemv, symv, hemv, etc.)

**Operations**: `sgemv`, `dgemv`, `cgemv`, `zgemv`, `ssymv`, `dsymv`, `chemv`, `zhemv`,
and all banded/triangular variants.

**Algorithm**: [MEASURE] — Need to verify whether the reference uses Kahan summation for
the inner dot-product accumulation or straightforward accumulation. Kahan is present in
ddot; whether the GEMV loop reuses that or does its own accumulation matters significantly.

**Error bound** [KNOWN for naive, MEASURE for Kahan]:

For the inner accumulation of k products per output element:
- Naive: relative error ≤ k × eps per output element
  - FP64, k=1000: ~12.6 digits
  - FP32, k=1000: ~4.3 digits
- With Kahan: error ≈ eps² × k, effectively unchanged from single-op error

| Metric                    | FP32 (naive) | FP64 (naive) | FP32 (Kahan) | FP64 (Kahan) |
|---------------------------|--------------|--------------|--------------|--------------|
| Guaranteed digits (P)     | ~4–6         | ~12–14       | 6            | 14           |
| max_certifiable_digits    | [MEASURE]    | [MEASURE]    | 5            | 12           |

**Action required**: Inspect a representative Level 2 implementation (e.g., `dgemv.c`) to
confirm whether Kahan summation is applied in the inner loop.

---

### 2.6 BLAS Level 3 — Matrix-matrix products (gemm, symm, hemm, trmm, etc.)

**Operations**: `sgemm`, `dgemm`, `cgemm`, `zgemm`, `ssymm`, `dsymm`, `chemm`, `zhemm`,
`strmm`, `dtrmm`, and all batched/strided variants.

**Algorithm**: Kahan summation confirmed in `dgemm_ref` (source comment explicitly states
"Kahan summation for numerical stability" and code uses compensation variable).

**Error bound** [KNOWN]:

Each C[i,j] element accumulates k products with Kahan compensation:
- FP64: effective error ≈ eps² × k → for k ≤ 10⁶, ≤ 5 × 10⁻²⁶, well within FP64 range
  → **~15 guaranteed digits regardless of k** (Kahan is the strong result here)
- FP32: effective error ≈ eps² × k → for k ≤ 10⁴, ≤ 1.4 × 10⁻¹⁰
  → **~6 guaranteed digits** for typical k

| Metric                    | FP32 | FP64 |
|---------------------------|------|------|
| Guaranteed digits (P)     | 6    | 15   |
| max_certifiable_digits    | 5    | 13   |

**Important note for the judge**: Most production backends (MKL, cuBLAS, OpenBLAS) do
**not** use Kahan summation in GEMM — they prioritize throughput and typically achieve
~13–14 digits for FP64. The reference will routinely outscore them on raw digits, which
is correct behavior. The judge should report accurate digits and let the router decide
whether the gap is acceptable for the developer's stated precision requirement.

---

### 2.7 LAPACK — Cholesky factorization (potrf)

**Operations**: `spotrf`, `dpotrf`, `cpotrf`, `zpotrf` and packed/banded variants.

**Algorithm**: Standard Cholesky (right-looking), without Kahan in the update steps.
Source (`dpotrf_ref.c`) confirms straightforward inner product in the update.

**Error bound** [KNOWN]:

Cholesky is backward stable: the computed factor $\hat{L}$ satisfies
$$\hat{L}\hat{L}^T = A + \delta A, \quad \|\delta A\|_F \leq cn^{3/2}\varepsilon\|A\|_F$$
where c is a small constant (~3 for standard Cholesky). In practice, n³/² × eps for
FP64, n=512: 512^1.5 × 2.22e-16 ≈ 2.6 × 10⁻¹²

Reconstruction residual $\|A - LL^T\|_F / \|A\|_F$ expected:
- FP64: ~12–13 digits for well-conditioned A, degrades with κ(A)
- FP32: ~5–6 digits

| Metric                          | FP32 | FP64 |
|---------------------------------|------|------|
| Reconstruction digits (P)       | 5    | 12   |
| max_certifiable_reconstruction  | 4    | 10   |

---

### 2.8 LAPACK — LU factorization (getrf)

**Operations**: `sgetrf`, `dgetrf`, `cgetrf`, `zgetrf` and banded variants.

**Algorithm**: Partial pivoting LU (`dgetrf_ref.c` confirmed). No Kahan in rank-1 update.

**Error bound** [KNOWN]:

LU with partial pivoting is backward stable in practice (growth factor g ≤ 2^(n-1)
worst case, but ~n^(2/3) empirically for random matrices). Reconstruction:
$$\|PA - LU\|_F / \|A\|_F \leq cn\varepsilon$$

- FP64: ~13–14 digits reconstruction for n ≤ 1000, well-conditioned A
- FP32: ~6 digits

| Metric                          | FP32 | FP64 |
|---------------------------------|------|------|
| Reconstruction digits (P)       | 5    | 12   |
| max_certifiable_reconstruction  | 4    | 10   |

**Caveat**: Growth factor blowup on adversarial inputs (extremely rare in practice) can
reduce reconstruction to ~8–9 digits FP64. Test corpus should include a growth-factor-
stress case (Kahan's pathological matrix) but it should be annotated as such so the
judge does not weight it equally with random inputs.

---

### 2.9 LAPACK — Linear solvers (getrs, potrs, gesv, posv)

**Operations**: `sgetrs`, `dgetrs`, `spotrs`, `dpotrs`, `sgesv`, `dgesv`, and variants.

**Algorithm**: Triangular solve after factorization. Forward/backward substitution.

**Primary judge metric**: Backward error (solution residual), not direct comparison.

$$\eta = \frac{\|b - Ax\|}{\|A\|\|x\| + \|b\|}$$

Achievable solution digits: approximately $P_{\text{type}} - \log_{10}(\kappa(A))$.

| Metric                          | FP32 | FP64 |
|---------------------------------|------|------|
| Residual digits (P, κ=1)        | 6    | 13   |
| max_certifiable_residual (κ=1)  | 5    | 11   |
| Achievable at κ=10³ (FP64)      | —    | ~10  |
| Achievable at κ=10⁶ (FP64)      | —    | ~7   |
| Achievable at κ=10¹²(FP64)      | —    | ~1   |

**Action required for judge**: Every linear solve test case in the corpus must have its
condition number recorded (`kappa_estimate` field in `fb_corpus_entry_t`) and must be used
to set the maximum certifiable digits for that specific case.

---

### 2.10 LAPACK — QR factorization (geqrf, orgqr, ormqr)

**Operations**: `sgeqrf`, `dgeqrf`, `cgeqrf`, `zgeqrf`, plus Q-reconstruction and apply.

**Algorithm**: Householder reflections. Backward stable.

**Reconstruction residual** $\|A - QR\|_F / \|A\|_F$ and **orthogonality** $\|Q^TQ - I\|_F$:
- FP64: both ~12–14 digits for well-conditioned A [MEASURE to confirm]
- FP32: ~5–6 digits [MEASURE]

Non-uniqueness: sign choices for Householder vectors. Different implementations produce
different Q and R that are both mathematically valid. Judge must use FB_JUDGE_FACTORIZATION
archetype (reconstruction + orthogonality, not direct vector comparison).

| Metric                    | FP32 | FP64 |
|---------------------------|------|------|
| Reconstruction digits (P) | 5    | 12   |
| Orthogonality digits (P)  | 5    | 12   |
| max_certifiable_digits    | 4    | 10   |

---

### 2.11 LAPACK — Symmetric/Hermitian eigendecomposition (syev, heev)

**Operations**: `ssyev`, `dsyev`, `cheev`, `zheev`, `ssyevd`, `dsyevd`, and driver variants.

**Algorithm**: Tridiagonalization (DSYTRD) followed by the symmetric QR algorithm or
divide-and-conquer. Standard backward-stable approaches.

**Judge metrics** (FB_JUDGE_SPECTRAL archetype):

1. **Eigenvalue digits**: Eigenvalues are real, unique (for simple spectra), and sortable.
   Direct comparison after sorting: $-\log_{10}(\|\lambda - \lambda^*\| / \|\lambda^*\|)$
   - FP64: ~13–14 digits [MEASURE]
   - FP32: ~5–6 digits [MEASURE]

2. **Reconstruction** $\|A - Q\Lambda Q^T\|_F / \|A\|_F$:
   - Representation-invariant: works regardless of eigenvector sign/ordering choices.
   - FP64: ~12–13 digits [MEASURE]
   - FP32: ~5 digits [MEASURE]

3. **Orthogonality** $\|Q^TQ - I\|_F / \|I\|_F$:
   - FP64: ~13 digits typical [MEASURE]
   - Slightly lower than eigenvalue digits is expected and normal.

4. **Eigenpair residuals** $\|Aq_i - \lambda_i q_i\| / (\|A\| + |\lambda_i|)$:
   - Deep audit mode only (expensive: n GEMV calls).

5. **Subspace comparison** (clustered eigenvalues only):
   - Triggered when relative eigenvalue gap < 10³ × eps for the precision type.
   
| Metric                          | FP32 | FP64 |
|---------------------------------|------|------|
| Eigenvalue max_certifiable      | 5    | 12   |
| Reconstruction max_certifiable  | 4    | 11   |
| Orthogonality max_certifiable   | 4    | 11   |
| ortho_slack (vs eigenvalue)     | 0.5  | 1.0  |

---

### 2.12 LAPACK — SVD (gesvd, gesdd)

**Operations**: `sgesvd`, `dgesvd`, `cgesvd`, `zgesvd`, `sgesdd`, `dgesdd` and variants.

**Algorithm**: Bidiagonalization followed by bidiagonal SVD. Backward stable.

**Judge metrics** (FB_JUDGE_SPECTRAL archetype):

1. **Singular value digits**: Singular values are non-negative, unique (for simple spectra),
   sortable in descending order. Direct comparison after sorting.

2. **Reconstruction** $\|A - U\Sigma V^H\|_F / \|A\|_F$.

3. **Left/right vector orthogonality**: $\|U^HU - I\|_F$ and $\|V^HV - I\|_F$.

4. **Singular triplet residuals** $\|Av_i - \sigma_i u_i\|$ and $\|A^H u_i - \sigma_i v_i\|$:
   - Deep audit mode only.

5. **Subspace comparison** for clustered/near-zero singular values.

| Metric                          | FP32 | FP64 |
|---------------------------------|------|------|
| Singular value max_certifiable  | 5    | 12   |
| Reconstruction max_certifiable  | 4    | 11   |
| Orthogonality max_certifiable   | 4    | 11   |
| cluster_threshold_multiplier    | 1e3  | 1e3  |

---

### 2.13 LAPACK — Non-symmetric eigendecomposition (geev)

**Operations**: `sgeev`, `dgeev`, `cgeev`, `zgeev` and expert variants.

**Algorithm**: Balance, reduce to Hessenberg form, QR iteration.

**Special non-uniqueness**: Real `sgeev`/`dgeev` return complex conjugate pairs as (wr, wi)
pairs. Different implementations may order the pair as $(\lambda, \bar\lambda)$ vs
$(\bar\lambda, \lambda)$.

**Judge policy**: Canonicalize (wr, wi) conjugate pairs to positive-imaginary-part-first
ordering before comparing eigenvalues. This is **safe canonicalization** — it does not
depend on eigenvector structure.

Eigenvectors for non-symmetric cases can correspond to non-orthogonal eigenbases.
Reconstruction $\|AX - X\Lambda\|_F / (\|A\|_F\|X\|_F)$ is the primary check. Direct
eigenvector comparison is inherently unreliable and should not be performed.

| Metric                          | FP32 | FP64 |
|---------------------------------|------|------|
| Eigenvalue max_certifiable      | 4    | 11   |
| Reconstruction max_certifiable  | 4    | 10   |
| Orthogonality applicability     | N/A for non-normal A |

---

### 2.14 FFT operations

**Algorithm**: [MEASURE] — FFT algorithm strategy in faster-blaster-reference TBD.

**Judge archetype**: FB_JUDGE_DIRECT (output is unique — FFT of a given input is uniquely
defined up to normalization convention).

**Critical caveat**: FFT implementations differ in normalization convention:
- Unnormalized forward: $X_k = \sum_n x_n e^{-2\pi i kn/N}$
- Normalized forward: divide by N
- Orthogonal: divide by √N

The judge metadata must carry a `normalization_mode` flag for FFT ops, and the judge must
normalize both candidate and reference outputs consistently before comparison. This is not
a new archetype — it is a metadata flag on FB_JUDGE_DIRECT.

**Error bound** for standard radix-2 FFT [KNOWN]:
- Relative error ≤ eps × log₂(N) for well-implemented algorithms
- FP64, N=4096: ≤ 2.22e-16 × 12 ≈ 2.7e-15 → ~14 digits
- FP32, N=4096: ≤ 1.19e-7 × 12 ≈ 1.4e-6 → ~6 digits

| Metric                    | FP32 | FP64 |
|---------------------------|------|------|
| Guaranteed digits (P)     | 6    | 14   |
| max_certifiable_digits    | 5    | 12   |

---

### 2.15 Sparse operations

**Archetype mapping** (no new archetypes needed):

| Operation class          | Judge archetype          | Notes |
|--------------------------|--------------------------|-------|
| SpMV (y = Ax)            | FB_JUDGE_DIRECT          | Unique output |
| Sparse triangular solve  | FB_JUDGE_SOLVE           | Backward error |
| Sparse Cholesky (ichol)  | FB_JUDGE_FACTORIZATION   | Reconstruction |
| SpGEMM                   | FB_JUDGE_DIRECT          | Unique output |
| Sparse eigensolvers      | FB_JUDGE_SPECTRAL        | As for dense |

Error bounds for sparse operations follow the same O(nnz × eps) or O(n × eps) patterns
as their dense counterparts, where n is replaced by the number of non-zeros actually
participating in each output element's computation.

---

## 3. Open Measurement Tasks

The following items are marked `[MEASURE]` above and require empirical confirmation before
the judge metadata table is considered complete:

| Priority | Item                                                        |
|----------|-------------------------------------------------------------|
| HIGH     | Confirm whether BLAS L2 (dgemv etc.) uses Kahan summation  |
| HIGH     | Empirical reconstruction digits for DGEQRF (QR)            |
| HIGH     | Empirical eigenvalue + reconstruction digits for DSYEV      |
| HIGH     | Empirical singular value + reconstruction digits for DGESVD |
| MEDIUM   | Confirm FFT algorithm strategy and normalization convention |
| MEDIUM   | Empirical reconstruction digits for sparse operations       |
| LOW      | Growth-factor behavior for LU on adversarial inputs         |

**Measurement procedure** (to be automated in `src/judge/corpus.c`):

1. Generate a batch of representative matrices for each family (normal, ill-conditioned,
   large, small, structured).
2. Compute reference output.
3. Compute reference output again with higher-precision scaffolding (e.g., accumulate
   in `long double` where available) to get a "super-reference."
4. Compare the two: the digits of agreement is the empirical guarantee P.
5. Record P alongside matrix properties (n, density, kappa, dtype).

---

## 4. Conservative Defaults for judge metadata table

Until measurement data is available, use these conservative defaults for populating the
`fb_op_judge_meta_t` table. These will be replaced with measured values as they are
collected.

| Judge archetype          | FP32 max_certifiable | FP64 max_certifiable |
|--------------------------|----------------------|----------------------|
| FB_JUDGE_DIRECT (L1/L3)  | 5                    | 12                   |
| FB_JUDGE_DIRECT (norm)   | 4                    | 10                   |
| FB_JUDGE_INDEX           | N/A                  | N/A                  |
| FB_JUDGE_FACTORIZATION   | 4                    | 10                   |
| FB_JUDGE_SOLVE           | 4 (κ=1)              | 10 (κ=1)             |
| FB_JUDGE_SPECTRAL        | 4                    | 10                   |

**Safety margin applied**: These defaults subtract 2 from the theoretical P values.
Once per-operation measurements are in, individual entries in the metadata table should
be updated with the measured values minus 2.

---

## 5. Algorithm audit checklist

For each new operation added to faster-blaster-reference, the implementing developer must
answer these questions and record them in the operation's source file header:

- [ ] Does the inner accumulation loop use Kahan compensation, naive summation, or FMA?
- [ ] Is the algorithm backward stable? (cite reference if unsure)
- [ ] What is the effective error bound in terms of n, eps, and kappa?
- [ ] Are there special edge cases that reduce accuracy (near-singular, near-zero diagonal)?
- [ ] What is the non-uniqueness class (see Section 2 archetype descriptions)?

This information feeds directly into the `fb_op_judge_meta_t` entry for that operation.
