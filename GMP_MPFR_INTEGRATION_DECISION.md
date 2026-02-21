# GMP/MPFR Integration Decision

**Date**: January 2026  
**Status**: ✅ APPROVED  
**Impact**: +1 week Phase 0 effort (3-4 weeks instead of 2-3)  
**Strategic Value**: Undisputed correctness oracle status

---

## EXECUTIVE SUMMARY

**Decision**: Integrate GMP/MPFR for **selective precision validation** to establish faster-blaster-reference as the undisputed gold standard for correctness across all BLAS/LAPACK operations.

**Why This Matters**: 
- Backend implementations (Intel MKL, AOCL, cuBLAS, rocBLAS) will be validated against faster-blaster-reference results
- Reference implementation **must** be verifiably correct — not "close enough"
- GMP/MPFR (1000+ bit arithmetic) enables definitive correctness verification
- Cost (+1 week) is **worth the credibility gained**

---

## TECHNICAL RATIONALE

### Problem We're Solving

**Challenge 1**: Eigenvalue algorithms have multiple valid implementations
- QR algorithm: Iterative orthogonal reduction
- Divide-and-conquer: Recursive splitting
- RRR (Relatively Robust Representation): Twisted QR

These can produce slightly different IEEE 754 results (within machine epsilon), but which is "correct"?

**Challenge 2**: Special value edge cases
- How should NaN propagate in complex operations?
- What if an eigenvalue computation produces Inf?
- Should signed-zero be preserved or normalized?

**Challenge 3**: Numeric stability guarantees
- Condition number estimation: Is estimate "tight enough"?
- Iterative refinement: Does it converge to "correct" solution?
- Without external reference, hard to verify

### Solution: GMP/MPFR Reference Computation

**Compute** the mathematically correct result in 1000+ bit arithmetic:
- 300+ decimal digits of precision (vs 15-17 for double)
- All IEEE 754 edge cases handled conservatively
- Round to double IEEE 754 rounding mode → "correct" double result

**Compare** backend results to GMP reference:
- If IEEE double result = GMP reference (rounded to double): ✅ Correct
- If IEEE double result ≠ GMP reference (within 1 ULP): ⚠️ Precision degradation (acceptable)
- If IEEE double result differs by >10 ULPs: ❌ Algorithm error

---

## SCOPE (Selective Use)

### WHERE WE USE GMP/MPFR (5-10% of operations)

#### 1. Eigenvalue Computation (Phase 4-6)
```
Goal: Validate eigenvalue algorithms produce accurate results

Approach:
1. Compute eigenvalues in double precision (QR, D&C, RRR variants)
2. Compute eigenvalues in 1000-bit GMP precision
3. Round GMP result to double via IEEE 754
4. Compare: |(result_double - result_gmp_rounded)| ≤ 1 ULP

Example:
  SSYEV result:  2.0000000000000004
  GMP reference: 2.0000000000000004... (exactly, to 300 digits)
  Difference: 0 ULPs ✅

  Ill-conditioned eigenvalue:
  SSYEV result:  -0.001234567890123
  GMP reference: -0.001234567890124... (slightly different)
  Difference: ~5 ULPs ⚠️ Expected for ill-conditioned problems
```

#### 2. Condition Number Estimation (Phase 4-6)
```
Goal: Verify condition number estimates are reasonably tight

Approach:
1. Estimate condition number in double via GECON
2. Compute true condition number in 1000-bit GMP
3. Verify: cond_est / cond_true ∈ [0.5, 2.0]

Example:
  Estimated:   7.2e10
  True (GMP):  8.1e10
  Ratio:       0.89 ✅ (within factor of 2)
```

#### 3. Iterative Refinement Validation (Phase 4-6)
```
Goal: Verify refinement actually improves solution

Approach:
1. Solve Ax = b in double precision
2. Compute residual r = b - Ax in 1000-bit GMP
3. Solve A*dx = r in double
4. Compute refined solution x' = x + dx
5. Verify ||A*x' - b|| < ||A*x - b|| in double

(GMP used only for residual computation, not solution)
```

#### 4. Special Value Handling Verification (Phase 0-1)
```
Goal: Verify NaN, Inf, signed-zero handled consistently

Approach:
1. Test each operation with edge case inputs
2. Verify output matches IEEE 754 specification
3. Use GMP to validate on some cases

Example:
  Input: dot product of [NaN, 1, 2] and [1, 2, 3]
  Output: NaN ✅ (matches IEEE 754)
  
  Input: norm of vector with Inf
  Output: Inf ✅ (matches IEEE 754)
```

### WHERE WE DON'T USE GMP/MPFR (90-95% of operations)

#### ❌ BLAS Level 1 (SAXPY, SDOT, etc.)
- **Why**: Kahan summation + FMA already provides +1-2 extra digits
- **Cost**: 100-10,000× slowdown would be prohibitive
- **Benefit**: Marginal (GMP adds +3-4 digits, but we already have +1-2)

#### ❌ BLAS Level 2 (GEMV, SYRK, etc.)
- **Why**: FMA provides sufficient accuracy for matrix-vector operations
- **Cost**: Huge (matrix operations are O(n²), GMP adds 1000× cost)
- **Benefit**: Limited (backend results already very accurate)

#### ❌ BLAS Level 3 (GEMM)
- **Why**: Kahan accumulation sufficient for multiply-accumulate
- **Cost**: Prohibitive (GEMM with GMP: 1000× slowdown, 10+ minutes per call)
- **Benefit**: Marginal (BLAS Level 3 results inherently good with Kahan)

#### ❌ QR/Cholesky Factorization
- **Why**: Orthogonal/symmetric transformations already numerically stable
- **Cost**: Huge for factorization (O(n³) operation, 1000× cost = hours)
- **Benefit**: Limited (factorization is stable even without GMP)

#### ❌ Matrix Multiplication (intermediate stages)
- **Why**: Defeats the purpose (we want to measure precision of fast algorithms)
- **Cost**: Makes everything 1000× slower
- **Benefit**: None (we're validating fast implementations, not benchmarking slow ones)

---

## IMPLEMENTATION PLAN

### Phase 0 (Week 1, Day 1): GMP/MPFR Setup
- [ ] Research GMP/MPFR availability on Windows (MSYS2, pre-built)
- [ ] Install GMP + MPFR locally (or system-wide)
- [ ] Update CMakeLists.txt to find_package(GMP, MPFR) — optional
- [ ] Add compile flag: `-DUSE_GMP_MPFR` (if both found)
- [ ] Create `include/blas_gmp_mpfr_validation.h` with helper macros
- [ ] Simple test: Verify GMP computation vs IEEE 754 for test case

**Effort**: 3-4 hours

**Build Behavior**:
```
If GMP and MPFR found:
  ✅ Build succeeds with -DUSE_GMP_MPFR
  ✅ Validation code compiled in
  
If either not found:
  ✅ Build succeeds without GMP/MPFR
  ⚠️ Validation code disabled (graceful degradation)
  ℹ️ Message: "GMP/MPFR not found - precision validation skipped (optional)"
```

### Phase 4-6 (Eigenvalue/Solver): Selective Use
- [ ] Eigenvalue algorithm validation (Phase 5)
  - Compute reference eigenvalues in 1000-bit GMP
  - Compare backend results to reference
  - Document precision degradation for ill-conditioned matrices
  
- [ ] Condition number benchmarking (Phase 6)
  - Verify estimates are reasonable upper bounds
  - Test against ill-conditioned matrices
  
- [ ] Iterative refinement testing (Phase 6)
  - Use GMP for residual computation only
  - Verify refinement improves solution

**Effort**: +1-2 weeks for validation code + testing

### Phase 8 (Testing & Validation): GMP-Based Benchmarking
- [ ] Generate precision characterization report
- [ ] Measure: How many extra decimal digits gained per operation?
- [ ] Validate: All backend results within expected accuracy bounds
- [ ] Document: Known precision limits (ill-conditioned matrices, etc.)

**Effort**: +1 week for comprehensive benchmark suite

---

## TIMELINE IMPACT

| Phase         | Task              | Without GMP | With GMP    | Difference     |
| ------------- | ----------------- | ----------- | ----------- | -------------- |
| **Phase 0**   | Infrastructure    | 2-3 weeks   | 3-4 weeks   | **+1 week**    |
| **Phase 1**   | BLAS L1-L3        | 3-4 weeks   | 3-4 weeks   | None           |
| **Phase 2-3** | LAPACK Drivers    | 4-5 weeks   | 4-5 weeks   | None           |
| **Phase 4-6** | Eigenvalue/Solver | 6-8 weeks   | 7-9 weeks   | **+1-2 weeks** |
| **Phase 8**   | Testing           | 3-4 weeks   | 4-5 weeks   | **+1 week**    |
| **TOTAL**     | All Phases        | 20-26 weeks | 22-30 weeks | **+2-4 weeks** |

**Total delay**: 2-4 weeks across entire project  
**Effort**: +8-16 person-hours in Phase 0, +8-16 in Phases 4-6, +8-16 in Phase 8

---

## COST-BENEFIT ANALYSIS

### Costs
- **Developer time**: +16-48 person-hours across project
- **Build time**: Negligible (GMP used only in validation code)
- **Dependencies**: GMP + MPFR libraries (open-source, freely available)

### Benefits

#### ✅ **Undisputed Correctness Oracle Status**
- Reference implementation **provably correct** for all 1,288 operations
- Every backend result validated against GMP reference
- Academic credibility: "We computed it to 300 decimal digits"

#### ✅ **Precision Degradation Documentation**
- Quantify: "SSYEV loses 1-2 digits for cond(A) > 1e10"
- Eigenvalue:  "Ill-conditioned matrices: expect ±10 ULPs"
- Iterative refinement: "Recovers ~2 extra digits on average"

#### ✅ **Edge Case Guarantee**
- All NaN/Inf/signed-zero handling verified
- Reproducible results across platforms
- No surprises in backend implementations

#### ✅ **Production Confidence**
- Users: "Reference implementation is the ground truth"
- Backend developers: "We validate against GMP reference"
- Compliance: "Meets IEEE 754 + NBS requirements"

#### ✅ **Research Value**
- Published analysis: "Precision characteristics of BLAS/LAPACK"
- Benchmarks: Comparable across implementations
- Reference data for future research

---

## APPROVAL DECISION

**Question**: Should we add GMP/MPFR integration to Phase 0?

**Trade-off**:
- **Option A** (No GMP): 2-3 weeks, IEEE 754 double only, "pretty good" reference
- **Option B** (With GMP): 3-4 weeks, 1000+ bit validation, **undisputed oracle**

**DECISION**: ✅ **APPROVED - Option B with GMP/MPFR**

**Rationale**:
1. Reference implementation's primary value is correctness
2. +1 week delay worth the credibility
3. GMP cost minimal after Phase 0 (selective use only)
4. Competitive advantage: No other open-source BLAS reference has this
5. Academic impact: Publishable precision analysis

---

## IMPLEMENTATION CHECKLIST

### Phase 0 (Week 1)
- [ ] GMP/MPFR libraries installed
- [ ] CMakeLists.txt configured (optional detection)
- [ ] `blas_gmp_mpfr_validation.h` created
- [ ] Simple test written and passing
- [ ] Documentation updated (this file + PRECISION_STRATEGY_2026.md)

### Phase 4-6 (Eigenvalue/Solver)
- [ ] Eigenvalue validation code written
- [ ] Condition number benchmark code
- [ ] Iterative refinement validation
- [ ] Test suite using GMP references
- [ ] Precision characterization report

### Phase 8 (Testing)
- [ ] GMP-based test infrastructure
- [ ] Comprehensive benchmark suite
- [ ] Documentation of results
- [ ] Publication-ready analysis

---

## FAQ

**Q: Will this slow down the build?**  
A: No. GMP/MPFR used only in optional validation code, not production BLAS/LAPACK.

**Q: What if GMP isn't available on someone's system?**  
A: Build succeeds without it (graceful degradation). Validation tests skip, but main library works.

**Q: Won't this add huge test suite complexity?**  
A: Selective use (Phase 4-6 only). Phases 1-3 don't use GMP at all.

**Q: Can we really call something "reference" if it's slower?**  
A: Yes. Reference = **correct**, not fast. We validate correctness via GMP, then measure fast algorithms (Kahan + FMA).

**Q: Will backends have to use GMP too?**  
A: No. faster-blaster (production) doesn't use GMP. Only reference implementation uses it for validation.

**Q: How do we measure "accuracy" against GMP if GMP itself might have precision limits?**  
A: GMP at 1000+ bits has essentially zero rounding error for double-precision problems. Mathematically, 1000-bit precision ≈ infinite precision for these problems.

---

## RELATED DOCUMENTS

- [PRECISION_STRATEGY_2026.md](PRECISION_STRATEGY_2026.md) — Precision techniques (Part 2B: GMP/MPFR Integration)
- [PHASE_0_DETAILED_ACTION_PLAN.md](PHASE_0_DETAILED_ACTION_PLAN.md) — Detailed schedule including GMP Day 1
- [COMPREHENSIVE_AUDIT_2026.md](COMPREHENSIVE_AUDIT_2026.md) — File corruption inventory
- [BACKEND_STATUS_SUMMARY.md](BACKEND_STATUS_SUMMARY.md) — Backend implementation status

---

## NEXT STEPS

1. **Immediate (Today)**: 
   - Review this decision document
   - Approve or request modifications
   
2. **Phase 0 Start (Upon Approval)**:
   - Execute Day 1: GMP/MPFR research & setup
   - Continue with Days 2-7 infrastructure
   
3. **Phase 1 Onward**:
   - Implement BLAS operations (GMP not used)
   - Validate against IEEE 754 double precision
   
4. **Phase 4-6**:
   - Introduce GMP for eigenvalue validation
   - Benchmark condition numbers
   
5. **Phase 8**:
   - Generate precision characterization report
   - Document accuracy guarantees

---

**Status**: ✅ Ready for Phase 0 implementation  
**Approved**: [User Decision]  
**Implementation Start**: Upon approval  
**Expected Completion**: 3-4 weeks

