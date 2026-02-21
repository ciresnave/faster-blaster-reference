# Phase 2 Roadmap - Performance Optimization & Complex-Precision Extension

**Date**: January 15, 2026  
**Status**: PLANNING  
**Phase**: 2 - Performance Benchmarking & Advanced Optimization

---

## Phase 2 Overview

Building on Phase 1's successful C23 foundation, Phase 2 focuses on:
1. **Quantifying performance gains** from C23 decorators
2. **Extending coverage** to complex-precision variants
3. **Adding advanced optimization hints** (restrict qualifiers, alignment)
4. **Integration with external BLAS libraries** for comparison

---

## Deliverables by Week

### Week 1: Performance Benchmarking Framework

**Objective**: Establish baseline performance metrics and validate C23 decorator effectiveness

#### Tasks
- [ ] Create benchmark harness for Level 1 operations
  - Small-vector benchmarks (n=100, 1K, 10K)
  - Large-vector benchmarks (n=1M, 10M, 100M)
  - Measure: throughput (GFLOPS), latency, cache efficiency

- [ ] Create benchmark harness for Level 2 operations
  - Small matrices (256x256, 512x512)
  - Medium matrices (1024x1024, 2048x2048)
  - Large matrices (4096x4096, 8192x8192)
  - Measure: GFLOPS, memory bandwidth utilization

- [ ] Create benchmark harness for Level 3 operations
  - GEMMs at various problem sizes
  - Compare to OpenBLAS, MKL, cuBLAS references
  - Measure: GFLOPS vs optimal, scaling

#### Deliverables
- `benchmarks/blas_l1_benchmark.c` - Level 1 harness
- `benchmarks/blas_l2_benchmark.c` - Level 2 harness
- `benchmarks/blas_l3_benchmark.c` - Level 3 harness
- `benchmarks/run_benchmarks.sh` - Execution script
- `PHASE2_WEEK1_BENCHMARK_RESULTS.md` - Results & analysis

**Expected Outcome**: Quantified performance gains from C23 decorators

---

### Week 2: Complex-Precision Level 2/3 Conversion

**Objective**: Extend C23 modernization to complex-precision matrix operations

#### Current State
- Level 2 complex variants (20 operations):
  - CGEMV, ZGEMV, CSYMV, ZSYMV, CHEMV, ZHEMV
  - CTRMV, ZTRMV, CTRSV, ZTRSV (10 operations × 2 precisions)

- Level 3 complex variants (20 operations):
  - CGEMM, ZGEMM, CSYMM, ZSYMM, CHEMM, ZHEMM
  - CTRMM, ZTRMM, CTRSM, ZTRSM (10 operations × 2 precisions)

#### Conversion Strategy

**Step 1**: Analyze current Fortran interfaces for complex operations
- [ ] Document FORTRAN→C calling conventions for complex types
- [ ] Identify unique patterns vs real-precision variants
- [ ] Create conversion templates

**Step 2**: Generate C23-compatible implementations
- [ ] Apply BLAS_L2_KERNEL decorator to all complex L2 ops
- [ ] Apply BLAS_L3_KERNEL decorator to all complex L3 ops
- [ ] Verify complex number compatibility with C23

**Step 3**: Validation
- [ ] Compile all 40 complex operations
- [ ] Zero-error compilation verification
- [ ] Type safety checks for complex types

#### Deliverables
- 10 complex Level 2 operation files (cgemv.c, zgemv.c, csymv.c, ...)
- 10 complex Level 3 operation files (cgemm.c, zgemm.c, csymm.c, ...)
- `PHASE2_WEEK2_COMPLEX_CONVERSION.md` - Conversion report

**Expected Outcome**: All 100 BLAS operations (60 real + 40 complex) decorated

---

### Week 3: Restrict Qualifiers & Advanced Attributes

**Objective**: Add advanced optimization hints for matrix operations

#### Restrict Qualifier Application

For Level 2/3 operations, add `restrict` to non-aliasing pointers:

```c
// Before
void dgemm_reference(const double* A, const double* B, double* C, ...)

// After with C23 declaration specifiers
[[gnu::pure]] [[gnu::nothrow]]
void dgemm_reference(const double * restrict A, 
                     const double * restrict B, 
                     double * restrict C, ...)
```

**Expected Benefits**:
- Enable aggressive compiler optimizations
- Potential 10-30% performance improvement
- Better vectorization and loop transformations

#### Tasks
- [ ] Document restrict qualifier strategy
- [ ] Apply to all 8 Level 2 operations (16 functions - float & double)
- [ ] Apply to all 8 Level 3 operations (16 functions - float & double)
- [ ] Complex variants: Add in Phase 2 Week 2 conversions

- [ ] Cache-line alignment hints
  - `[[gnu::aligned(64)]]` for matrices
  - Benefit: Reduced cache conflicts (~5% improvement)

- [ ] Hot function placement
  - `[[gnu::hot]]` for frequently called operations
  - Benefit: Better instruction cache utilization

#### Deliverables
- Updated Level 2/3 operation files with restrict qualifiers
- Enhanced `blas_attributes.h` with alignment macros
- `PHASE2_WEEK3_OPTIMIZATION_HINTS.md` - Changes & rationale

**Expected Outcome**: 30 matrix operations with restrict qualifiers + alignment hints

---

### Week 4: Integration & Comparative Analysis

**Objective**: Integrate with ecosystem and validate Phase 2 improvements

#### Comparative Benchmarking

Run enhanced operations against:
- OpenBLAS (reference optimized implementation)
- Intel MKL (commercial baseline)
- cuBLAS (GPU variant for reference)

**Metrics to Capture**:
- GFLOPS vs each baseline
- Memory bandwidth utilization
- L1/L2/L3 cache hit rates
- Vectorization efficiency (scalar vs SIMD)
- Energy consumption (if tools available)

#### Tasks
- [ ] Set up comparative benchmark environment
- [ ] Run all benchmarks: L1, L2, L3 vs baselines
- [ ] Analyze scalability (single-thread vs multi-thread)
- [ ] Profile with `perf` to identify optimization opportunities
- [ ] Document findings and recommendations

#### Integration Points
- [ ] Test with existing LAPACK computational routines
- [ ] Verify no regression in dependent operations
- [ ] Update CMakeLists.txt for Phase 2 components
- [ ] Create integration test suite

#### Deliverables
- `PHASE2_WEEK4_BENCHMARK_COMPARISON.md` - Detailed analysis
- `PHASE2_PERFORMANCE_SUMMARY.md` - Executive summary
- Updated CMakeLists.txt with Phase 2 targets
- Integration test results
- Recommendations for Phase 3

**Expected Outcome**: Validated performance improvements, clear phase 3 priorities

---

## Performance Targets

### Realistic Expectations (C23 Decorators on Netlib Code)

| Operation Level     | Optimization         | Expected Improvement |
| ------------------- | -------------------- | -------------------- |
| **Level 1**         | Always-inline + pure | 5-15%                |
| **Level 2**         | Pure + no-throw      | 8-12%                |
| **Level 3**         | Pure + no-throw      | 3-8%                 |
| **With restrict**   | + alias analysis     | +10-30%              |
| **Overall Phase 2** | All optimizations    | **15-40% total**     |

*Note: Results depend on:*
- *Compiler optimization level (-O3)*
- *Problem size*
- *CPU architecture (Zen 4, Cascade Lake, etc.)*
- *Cache efficiency*

---

## Key Decisions & Rationale

### Why Phase 2 Benchmarking First?
1. **Validate Phase 1 work** - Ensure decorators actually help
2. **Establish baseline** - Measure before/after accurately
3. **Identify bottlenecks** - Guide optimization priorities
4. **Inform Phase 3** - Data-driven planning

### Why Complex Variants in Week 2?
1. **Complete BLAS coverage** - Hit 100 operations milestone
2. **Maintain momentum** - Build on Phase 1 patterns
3. **Enable fair comparison** - Test full implementation
4. **Prepare for advanced features** - Restrict qualifiers need both real & complex

### Why Restrict Qualifiers in Week 3?
1. **High-impact optimization** - Most benefit for effort
2. **Works synergistically** - Better with already-decorated code
3. **Low risk** - Doesn't change semantics if contracts met
4. **Portable** - Widely supported in modern C

---

## Dependencies & Prerequisites

### Required Tools
- ✅ Clang 18.1.8 (for C23 support)
- ✅ Ninja build system (already in place)
- ✅ CMake 3.24+ (already configured)
- ⏳ Performance profiling tools:
  - `perf` (Linux) or Windows Performance Toolkit
  - PAPI for cache event counting
  - Likwid for hardware counters (optional)

### Known Challenges
1. **Fortran→C23 conversion** - Complex variant interfaces need careful handling
2. **Restrict qualifier contracts** - Must guarantee non-aliasing at call sites
3. **Compiler variability** - Results may differ with GCC vs Clang
4. **Benchmark noise** - Large systems need careful isolation & averaging

---

## Success Criteria

Phase 2 is successful when:

✅ **Week 1**: Benchmark framework operational, baseline metrics captured  
✅ **Week 2**: All 100 BLAS operations (60 real + 40 complex) compile with decorators  
✅ **Week 3**: Restrict qualifiers applied to 32 matrix operations (L2+L3, real+complex)  
✅ **Week 4**: Performance analysis complete, Phase 3 priorities clear  

**Overall**: Demonstrate measurable performance improvements (target: 15%+ for Level 1, 10%+ for Level 2/3)

---

## Estimated Effort

| Week      | Tasks                                            | Estimated Hours |
| --------- | ------------------------------------------------ | --------------- |
| 1         | Benchmark harness × 3 levels                     | 20-25 hours     |
| 2         | Complex conversion × 20 operations               | 15-20 hours     |
| 3         | Restrict qualifiers × 32 operations + attributes | 12-15 hours     |
| 4         | Integration, benchmarking, analysis              | 20-25 hours     |
| **Total** | **Phase 2**                                      | **67-85 hours** |

*Assumes prior BLAS/C23 knowledge; learning curve can add 10-15 hours*

---

## Phase 3 Preview (Post-Phase 2)

Once Phase 2 validation confirms optimization benefits, Phase 3 will focus on:

1. **Advanced type dispatch** - Generic function selection
2. **SIMD optimization** - Explicit vectorization hints
3. **Thread-safe variants** - Atomic operations
4. **Safe operation wrappers** - Bounds checking, error handling
5. **Auto-tuning framework** - Runtime parameter selection

---

## Notes & Recommendations

### For Phase 2 Success
- **Start Week 1** with simple benchmarks (single-threaded, warm cache)
- **Document all assumptions** in benchmark code
- **Run each benchmark 10+ times** to reduce noise
- **Use `-O3` and `-march=native`** for fair comparison
- **Pin threads to cores** if multi-threaded testing

### Risk Mitigation
- If complex conversion blocked: Can parallelize with Week 3 restrict qualifiers
- If benchmarking shows no improvement: Profile to understand compiler behavior
- If restrict qualifier contracts fail: Fall back to selective application
- If integration tests fail: Rollback to Phase 1 and debug incrementally

---

## Next Action

**Start Phase 2 Week 1** when ready:

```bash
cd c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference
mkdir -p benchmarks
# Create benchmark harness files (blas_l1_benchmark.c, etc.)
# Configure CMakeLists.txt to include benchmark targets
# Run initial baseline measurements
```

---

**Status**: Phase 2 Roadmap - Ready for Week 1 Kickoff ✅

