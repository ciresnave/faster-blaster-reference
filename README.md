# BLAS/LAPACK Reference Implementation

The **Beacon of Truth** - A portable, high-precision reference implementation of BLAS and LAPACK operations for validation and benchmarking.

## Vision

This project provides a complete, portable reference implementation of the BLAS (Basic Linear Algebra Subprograms) and LAPACK (Linear Algebra Package) specifications with emphasis on **correctness over performance**.

This serves as:
1. **Validation standard** for other backends (cuBLAS, rocBLAS, MKL, OpenBLAS, etc.)
2. **Educational resource** for understanding algorithm implementations
3. **Portable fallback** for systems without optimized backends
4. **Community contribution** - reusable by any project needing reference BLAS/LAPACK

## Design Principles

### ✅ Correctness First
- Maximum numerical accuracy (quad-precision intermediate calculations where needed)
- Kahan summation for dot products
- Compensated algorithms for matrix operations
- IEEE 754 strict compliance
- Comprehensive edge case handling (denormals, infinities, NaNs)

### ❌ No Performance Optimizations
- Pure C99 implementation (no SIMD, no parallelization)
- No vendor-specific tricks
- Same speed on all hardware (intentionally slow)
- Focus: Correctness validation, not speed

### 🎯 Verified Coverage Snapshot (2026-02-25)

Coverage is tracked from generated reports in `build/`:

- **Appendix coverage** (`build/appendix_missing_summary.txt`)
  - Total appendix ops: `2254`
  - Implemented: `1920`
  - Missing: `334`
  - Coverage: `85.18%`
- **Superset refined coverage** (`build/spec_coverage_missing_ops_refined.txt`)
  - Extracted ops: `1279`
  - Missing: `0`
  - Coverage: `100.00%`
- **Superset scoped coverage** (`build/spec_coverage_missing_ops_scoped.txt` + `build/spec_coverage_section_breakdown.txt`)
  - Extracted ops: `1683`
  - Missing: `0`
  - Coverage: `100.00%`

`build/spec_coverage_missing_ops.txt` reports `98.95%` (1712 extracted, 18 missing) because it includes non-operation interface/type tokens.

For full details and regeneration commands, see `CURRENT_COVERAGE_STATUS.md`.

## Architecture

```
blas-lapack-reference/
├── CMakeLists.txt              # Build configuration
├── cmake/                       # CMake modules
│   ├── DetectCPU.cmake
│   └── ConfigureCompiler.cmake
├── include/
│   ├── blas_reference.h         # BLAS API (cblas_* functions)
│   ├── lapack_reference.h       # LAPACK API (LAPACK_* functions)
│   ├── ieee754_utils.h          # Floating-point utilities
│   └── precision_support.h      # Quad-precision helpers
├── src/
│   ├── blas/
│   │   ├── level1/              # SROTG, SDOT, SSCAL, etc.
│   │   ├── level2/              # SGEMV, SSYMV, STRSV, etc.
│   │   └── level3/              # SGEMM, SSYMM, STRMM, etc.
│   ├── lapack/
│   │   ├── drivers/             # SGESV, SSYEV, SGELS, etc.
│   │   ├── computational/       # SGETRF, SGEQRF, etc.
│   │   └── auxiliary/           # SLARF, SLARFG, etc.
│   └── utils/
│       ├── ieee754.c            # IEEE 754 manipulation
│       ├── quad_precision.c     # Quad-precision math
│       └── constants.c          # Mathematical constants
├── tests/
│   ├── CMakeLists.txt
│   ├── test_blas_level1.c
│   ├── test_blas_level2.c
│   ├── test_blas_level3.c
│   ├── test_lapack_drivers.c
│   ├── test_lapack_computational.c
│   ├── test_lapack_auxiliary.c
│   ├── test_ieee754.c
│   └── test_edge_cases.c
├── benchmarks/
│   ├── CMakeLists.txt
│   ├── bench_blas_level1.c
│   ├── bench_blas_level2.c
│   └── bench_blas_level3.c
├── docs/
│   ├── ALGORITHM_NOTES.md       # Implementation details
│   ├── PRECISION_ANALYSIS.md    # Accuracy characterization
│   ├── EDGE_CASES.md            # Known tricky cases
│   └── VALIDATION_PROTOCOL.md   # How to validate
└── CONTRIBUTING.md              # How to contribute

```

## Features

### Numerical Accuracy
- **Double precision (64-bit)**: IEEE 754 exact compliance
- **Single precision (32-bit)**: Conservative rounding
- **Complex support**: Full complex number operations (C/Z variants)
- **Quad precision**: Intermediate calculations use higher precision where beneficial
- **Kahan summation**: Maintains accuracy in dot products
- **Compensated algorithms**: Extra accuracy for matrix operations

### Edge Case Handling
- **Denormalized numbers**: Correctly handled
- **Infinities & NaNs**: Proper propagation
- **Zero-length vectors**: Correct behavior
- **NaN in input**: Deterministic output
- **Very large/small values**: No overflow/underflow

### Integration

```c
// Include reference headers
#include "blas_reference.h"
#include "lapack_reference.h"

// Use standard CBLAS/LAPACK API
double result = cblas_ddot(n, x, 1, y, 1);
LAPACK_dgesv(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
```

### Quality Assurance

1. **Comprehensive Test Suite**
   - Unit tests for every operation
   - Edge case testing (denormals, infinities, NaNs)
   - Numerical accuracy validation
   - Dimension boundary testing (n=0, 1, very large)

2. **Validation Against Standards**
   - BLAS conformance testing
   - LAPACK test suite compatibility
   - NumPy/SciPy cross-validation
   - MATLAB comparison (where applicable)

3. **Documentation**
   - Algorithm descriptions with references to papers
   - Accuracy characterization per operation
   - Known precision limitations documented
   - Validation protocols documented

## Building

### Requirements
- C99 compiler (GCC, Clang, MSVC)
- CMake 3.15+
- Optional: CBLAS/LAPACK development headers (for validation tests)

### Build Steps
```bash
git clone https://github.com/faster-blaster/blas-lapack-reference.git
cd blas-lapack-reference
mkdir build && cd build
cmake .. -DBUILD_TESTS=ON -DBUILD_BENCHMARKS=ON
cmake --build . --config Release
ctest
```

### Windows Clang + Ninja

On Windows, the recommended path is the bootstrap script in [bootstrap_windows_clang_env.ps1](bootstrap_windows_clang_env.ps1). It discovers LLVM, Visual Studio Build Tools, Ninja, and the Windows SDK, then sets the environment CMake and `lld-link` need.

```powershell
.\bootstrap_windows_clang_env.ps1 -Configure -BuildDir build-extended
cmake -P build-extended/final_ninja_patch.cmake
cmake --build build-extended --parallel
ctest --test-dir build-extended --output-on-failure
```

If you are running inside VS Code, the checked-in tasks `Bootstrap Configure Windows Clang`, `Bootstrap Build Windows Clang`, and `Bootstrap Test Windows Clang` wrap the same sequence.

If you only want to populate `PATH`, `INCLUDE`, `LIB`, and the Windows SDK environment variables for the current shell, dot-source the script so the environment changes persist in your current PowerShell session:

```powershell
. .\bootstrap_windows_clang_env.ps1
```

### External Focused Test Runs

If VS Code drops terminal output for focused test slices, run the checked-in helper from a normal PowerShell or Command Prompt window. It writes `build.log`, per-test logs, and `summary.{txt,json}` under `external-test-logs\` so the results can be inspected later.

```powershell
.\run_focused_test_slice.cmd -Manifest .\test-manifests\pending_header_routing_validation.txt
```

To reuse existing executables without rebuilding them first:

```powershell
.\run_focused_test_slice.cmd -SkipBuild -Targets test_dppcon_basic,test_sppcon_basic
```

### CMake Options
```
-DBUILD_TESTS=ON/OFF              # Build test suite
-DBUILD_BENCHMARKS=ON/OFF         # Build benchmark suite
-DENABLE_QUAD_PRECISION=ON/OFF    # Use __float128 for extra precision
-DVALIDATE_AGAINST_REFERENCE=ON/OFF  # Cross-validate against other libraries
```

## Usage

### As Fallback Backend
```c
// Initialize with reference backend (slowest but most accurate)
fb_backend_t *backend = fb_backend_create("reference");

// Use like any other backend
fb_result_t result = backend->sgemm(trans_a, trans_b, m, n, k, 
                                   alpha, a, lda, b, ldb, beta, c, ldc);
```

### As Validation Tool
```c
// Run operation on all backends
result_fast = backend_fast->dgesv(n, nrhs, a_fast, lda, ipiv, b_fast, ldb, &info);
result_ref = backend_ref->dgesv(n, nrhs, a_ref, lda, ipiv, b_ref, ldb, &info);

// Compare accuracy
accuracy = compare_results(result_ref, result_fast);
assert(accuracy > 0.9999);  // Must match to 99.99%
```

### As Educational Resource
```c
// Every function has detailed comments explaining:
// - Algorithm used (with paper reference)
// - Numerical stability analysis
// - Why this specific implementation
// - Where accuracy may be lost
// - What edge cases need special handling
```

## Performance Expectations

⚠️ **This is intentionally slow!**

Expected performance vs. optimized backends:
- **BLAS Level 1**: ~0.01x speed of optimized (memory bandwidth limited)
- **BLAS Level 2**: ~0.1x speed of optimized (cache efficiency lost)
- **BLAS Level 3**: ~0.001-0.01x speed of optimized (no cache blocking, no SIMD)

**Use for:**
- ✅ Validation and correctness checking
- ✅ Fallback on unsupported platforms
- ✅ Educational understanding
- ✅ Testing edge cases

**Don't use for:**
- ❌ Production performance
- ❌ Large-scale computations
- ❌ Time-critical applications

## Contributing

### How to Add New Operations

1. **Create implementation file**: `src/blas/level3/sgemm.c`
2. **Write comprehensive tests**: `tests/test_sgemm.c`
3. **Document algorithm**: Comments + `docs/ALGORITHM_NOTES.md`
4. **Add to build system**: Update `CMakeLists.txt`
5. **Validate accuracy**: Run test suite

### Standards Compliance

All implementations must:
- ✅ Follow BLAS/LAPACK specification exactly
- ✅ Handle all data types (S/D/C/Z)
- ✅ Pass all edge cases
- ✅ Maintain IEEE 754 compliance
- ✅ Include comprehensive documentation
- ✅ Have >95% test code coverage

## License

[Choose: MIT, Apache 2.0, BSD-3, etc.]

## References

### Standards
- [BLAS Reference Guide](http://www.netlib.org/blas/)
- [LAPACK Reference Guide](http://www.netlib.org/lapack/)
- [CBLAS Standard](http://www.netlib.org/blas/blast-forum/)
- [IEEE 754 Standard](https://en.wikipedia.org/wiki/IEEE_754)

### Key Papers
- Kahan, "Acuracy of Floating-Point Arithmetic" (1965)
- Higham, "Accuracy and Stability of Numerical Algorithms" (2002)
- Demmel & Hida, "Fast and Accurate Floating Point Summation" (2003)

### Related Projects
- [Netlib BLAS](http://www.netlib.org/blas/)
- [LAPACK](http://www.netlib.org/lapack/)
- [OpenBLAS](https://www.openblas.net/)
- [NumPy/SciPy](https://numpy.org/)

## Contact

For questions, issues, or contributions, please visit:
- GitHub Issues: https://github.com/faster-blaster/blas-lapack-reference/issues
- Discussions: https://github.com/faster-blaster/blas-lapack-reference/discussions

---

**Part of the faster-blaster ecosystem for heterogeneous BLAS/LAPACK dispatch**

