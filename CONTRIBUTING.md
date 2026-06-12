# Contributing to BLAS/LAPACK Reference

Thank you for contributing to the **Beacon of Truth** - the high-precision reference implementation of BLAS and LAPACK!

## How Can You Help?

### 1. Implementing Operations

The reference backend needs **1248 operations**:
- **BLAS Level 1**: 56 operations (add more in `src/blas/level1/`)
- **BLAS Level 2**: 74 operations (add more in `src/blas/level2/`)
- **BLAS Level 3**: 27 operations (add more in `src/blas/level3/`)
- **LAPACK Drivers**: 220 operations (add more in `src/lapack/drivers/`)
- **LAPACK Computational**: 491 operations (add more in `src/lapack/computational/`)
- **LAPACK Auxiliary**: 380 operations (add more in `src/lapack/auxiliary/`)

### 2. Testing & Validation

- Write comprehensive test cases
- Validate against NumPy/SciPy
- Test edge cases (denormals, infinities, NaNs)
- Profile numerical accuracy

### 3. Documentation

- Explain algorithm choices with paper references
- Document accuracy characteristics
- Explain edge case handling
- Add usage examples

## Windows Clang Contributor Workflow

On Windows, use the repo bootstrap script instead of relying on a pre-opened Visual Studio developer shell. The script discovers LLVM, the MSVC toolset, Ninja, and the Windows SDK/UCRT layout on the current machine.

```powershell
.\bootstrap_windows_clang_env.ps1 -Configure -BuildDir build-extended
cmake -P build-extended/final_ninja_patch.cmake
cmake --build build-extended --parallel
ctest --test-dir build-extended --output-on-failure
```

The `cmake -P build-extended/final_ninja_patch.cmake` step is required after configure for the current Clang + Ninja + Windows import-library workaround.

If you prefer VS Code task entry points, use `Bootstrap Configure Windows Clang`, `Bootstrap Build Windows Clang`, and `Bootstrap Test Windows Clang` from the checked-in [tasks.json](.vscode/tasks.json).

The GitHub Actions Windows smoke workflow uses the same bootstrap, patch, build, and test sequence so contributor instructions and CI stay aligned.

## Implementation Template

### Step 1: Create Implementation File

Create `src/blas/level3/sgemm.c`:

```c
/**
 * SGEMM: Single-precision General Matrix-Matrix product
 * 
 * Performs: C := alpha * op(A) * op(B) + beta * C
 * where op() is transpose or identity
 * 
 * Algorithm: Simple triple-nested loop (no optimization)
 * Reference: BLAS specification, Dongarra et al.
 */

#include "blas_reference.h"

void sgemm(char *transa, char *transb, int *m, int *n, int *k,
           float *alpha, float *a, int *lda, float *b, int *ldb,
           float *beta, float *c, int *ldc) {
    // Handle transposes
    int ta = (*transa == 'T' || *transa == 't');
    int tb = (*transb == 'T' || *transb == 't');
    
    // Triple nested loop - simple but correct
    for (int i = 0; i < *m; i++) {
        for (int j = 0; j < *n; j++) {
            float cij = 0.0f;
            for (int p = 0; p < *k; p++) {
                int ai = ta ? p * (*lda) + i : i * (*lda) + p;
                int bi = tb ? j * (*ldb) + p : p * (*ldb) + j;
                cij += a[ai] * b[bi];
            }
            c[i * (*ldc) + j] = *alpha * cij + *beta * c[i * (*ldc) + j];
        }
    }
}
```

### Step 2: Write Tests

Create `tests/test_sgemm.c`:

```c
#include <stdio.h>
#include "blas_reference.h"

void test_sgemm_simple() {
    // Test: C = A * B
    int m = 2, n = 2, k = 2;
    float a[] = {1, 2, 3, 4};  // 2x2
    float b[] = {5, 6, 7, 8};  // 2x2
    float c[4] = {0};
    float alpha = 1.0f, beta = 0.0f;
    
    sgemm("N", "N", &m, &n, &k, &alpha, a, &m, b, &k, &beta, c, &m);
    
    // Expected: [[19, 22], [43, 50]]
    assert(fabs(c[0] - 19.0f) < 1e-6);
    assert(fabs(c[1] - 22.0f) < 1e-6);
    assert(fabs(c[2] - 43.0f) < 1e-6);
    assert(fabs(c[3] - 50.0f) < 1e-6);
}

void test_sgemm_denormals() {
    // Test with denormalized numbers
    float tiny = 1e-45f;  // Below normal range
    float a[] = {tiny, tiny, tiny, tiny};
    float b[] = {1, 1, 1, 1};
    float c[4] = {0};
    float alpha = 1.0f, beta = 0.0f;
    
    sgemm("N", "N", 2, 2, 2, &alpha, a, 2, b, 2, &beta, c, 2);
    
    // Verify correct handling of denormals
}
```

### Step 3: Update CMakeLists.txt

Add to `CMakeLists.txt`:

```cmake
set(BLAS_SOURCES
    src/blas/level3/sgemm.c
    # ... more files
)
```

### Step 4: Document Algorithm

Create/update `docs/ALGORITHM_NOTES.md`:

```markdown
## SGEMM - Single-Precision General Matrix-Matrix Product

**Algorithm**: Simple triple-nested loop
- No cache optimization
- No SIMD
- Fully portable

**Accuracy**: IEEE 754 compliant
- Single rounding per operation
- ~machine epsilon relative error

**Edge Cases**:
- Handles denormalized inputs
- Preserves NaN propagation
- Correct handling of infinity
```

## Code Standards

### ✅ Must Do

1. **Follow BLAS/LAPACK specification exactly**
   - Same parameter names as spec
   - Same behavior for edge cases
   - Same error handling

2. **Handle all data types**
   - Real: S (float), D (double)
   - Complex: C (complex float), Z (complex double)
   - All 4 variants of each operation

3. **IEEE 754 Compliance**
   - Correct rounding
   - Proper NaN/Inf handling
   - Denormal support
   - No undefined behavior

4. **Comprehensive Tests**
   - Normal cases
   - Edge cases (zero, denormal, infinity, NaN)
   - Boundary conditions (n=0, n=1, very large n)
   - Performance characteristics

5. **Clear Documentation**
   - Algorithm reference
   - Accuracy analysis
   - Known limitations
   - Usage examples

### ❌ Don't Do

- ❌ Use platform-specific tricks
- ❌ Optimize for speed (intentionally slow!)
- ❌ Skip edge case handling
- ❌ Use undefined behavior
- ❌ Rely on compiler optimizations
- ❌ Add SIMD instructions

## Testing Checklist

For each operation, test:

- [ ] Normal input (typical values)
- [ ] Zero input
- [ ] Small values (denormal threshold)
- [ ] Large values (near overflow)
- [ ] Infinity input
- [ ] NaN input
- [ ] Mixed signs
- [ ] Dimension edge cases (n=0, n=1, n=1000000)
- [ ] Accuracy vs reference (NumPy, MATLAB, etc.)

## Pull Request Process

1. **Create a feature branch**
   ```bash
   git checkout -b implement/sgemm
   ```

2. **Implement operation + tests**
   - Follow template above
   - Run test suite: `ctest`
   - Validate accuracy: `cmake -DVALIDATE_AGAINST_REFERENCE=ON`

3. **Document your changes**
   - Update docs/ALGORITHM_NOTES.md
   - Add usage examples
   - Document accuracy characteristics

4. **Submit PR with:**
   - Clear title: "Implement SGEMM"
   - Description: What operation, algorithm, accuracy
   - Test results: All tests passing
   - Validation: Cross-check vs NumPy/reference

## Performance Expectations

This is intentionally slow! Typical performance:

- **BLAS Level 1**: 0.01x - 0.1x optimized
- **BLAS Level 2**: 0.01x - 0.1x optimized
- **BLAS Level 3**: 0.001x - 0.01x optimized

If your implementation is too fast, you may have:
- Enabled compiler optimizations beyond what's safe
- Used platform-specific intrinsics
- Relied on SIMD

This is OK! Correctness is priority #1.

## Questions?

- Open an issue: https://github.com/faster-blaster/blas-lapack-reference/issues
- Start a discussion: https://github.com/faster-blaster/blas-lapack-reference/discussions
- Ask on related papers for algorithm details

## References

- [BLAS Spec](http://www.netlib.org/blas/blast-forum/cblas.pdf)
- [LAPACK Spec](http://www.netlib.org/lapack/)
- [IEEE 754](https://en.wikipedia.org/wiki/IEEE_754)
- Higham, "Accuracy and Stability of Numerical Algorithms"
- Shewchuk, "Adaptive Precision Floating-Point Arithmetic"

---

Thanks for helping build the "Beacon of Truth" for BLAS/LAPACK!

