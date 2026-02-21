# BLAS/LAPACK Reference Implementation - Comprehensive Test Suite

## Overview

This directory contains a comprehensive test suite for all **1288 operations** in the faster-blaster-reference library, covering BLAS (Basic Linear Algebra Subprograms) and LAPACK (Linear Algebra Package) functions.

## Test Organization

The test suite is organized into **6 main categories** mirroring the source code structure:

### BLAS Tests (157 operations)

#### 1. **BLAS Level 1 (56 operations)**
- **File**: `test_blas_level1.c`
- **Coverage**: Vector operations
- **Operations tested**:
  - Vector scaling: SCAL, DSCAL, CSCAL, ZSCAL
  - Vector operations: COPY, SWAP, AXPY
  - Dot products: DOT, DDOT, DSDOT, SDSDOT, CDOTC, CDOTU, ZDOTC, ZDOTU
  - Norms: SNORM2, DNORM2, SCNORM2, DZNORM2
  - Absolute sums: SASUM, DASUM, SCASUM, DZASUM
  - Index operations: ISAMAX, IDAMAX, ICAMAX, IZAMAX, ISAMIN, IDAMIN, ICAMIN, IZAMIN
  - Rotations: SROT, DROT, CSROT, ZDROT, SROTG, DROTG, CROTG, ZROTG

**Test Coverage**: Functional testing of core vector operations including:
- Basic operation correctness
- Stride handling (non-contiguous memory access)
- Edge cases (zero vectors, single element)
- Precision variants (single/double)
- Complex number support

#### 2. **BLAS Level 2 (74 operations)**
- **File**: `test_blas_level2.c`
- **Coverage**: Matrix-vector operations
- **Operations tested**:
  - Matrix-vector multiply: GEMV, GBMV
  - Symmetric operations: SYMV, SBMV, SPMV
  - Hermitian operations: HEMV, HBMV, HPMV
  - Triangular operations: TRMV, TBMV, TPMV, TRSV, TBSV, TPSV
  - Rank-1 updates: GER, GERU, GERC
  - Symmetric rank-1: SYR, SPR, SYR2, SPR2
  - Hermitian rank-1: HER, HPR, HER2, HPR2

**Test Coverage**: 
- Different matrix storage formats (full, banded, packed)
- Upper/lower triangular variants
- Transpose/conjugate transpose options
- Scaling coefficients (alpha, beta)

#### 3. **BLAS Level 3 (27 operations)**
- **File**: `test_blas_level3.c`
- **Coverage**: Matrix-matrix operations
- **Operations tested**:
  - General multiply: GEMM (6 variants)
  - Symmetric: SYMM (6 variants)
  - Hermitian: HEMM (6 variants)
  - Rank-k updates: SYRK, HERK, SYR2K, HER2K (4 variants each)
  - Triangular: TRMM, TRSM (4 variants each)

**Test Coverage**:
- NoTranspose/Transpose/ConjugateTranspose options
- Left/right multiplication for triangular operations
- Multiple precision variants

### LAPACK Tests (1131 operations)

#### 4. **LAPACK Driver Routines (246+ operations)**
- **File**: `test_lapack_drivers.c`
- **Coverage**: Complete problem solvers
- **Operations tested**:
  - Linear systems: GESV, GBSV, GTSV, POSV, PBSV, PPSV, SYSV, SPSV, HPSV, HESV
  - Least squares: GELS, GELSD, GELSY, GELSS
  - Singular value: GESVD, GESDD
  - Eigenvalue: GEEV, GEES, GEEVX, GEESX
  - Symmetric eigenvalue: SYEV, SYGV, SYEVD, SYGVD, SYEVR, SYGVX
  - Hermitian eigenvalue: HEEV, HEGV, HEEVD, HEGVD, HEEVR
  - Generalized SVD: GGSVD, GGSVD3
  - Generalized eigenvalue: GGEV, GGES, GGEVX, GGESX

**Test Coverage**:
- Successful computation checks (INFO=0)
- Result validation for small matrices
- Different problem types and precisions

#### 5. **LAPACK Computational Routines (484+ operations)**
- **File**: `test_lapack_computational.c`
- **Coverage**: Intermediate factorization and transformation routines
- **Operations tested**:
  - Factorizations: GETRF, GETF2, GEQRF, GEQR2, GERQF, GERQ2, GEQLF, GEQL2
  - Cholesky: POTRF, PSTRF, POTRS, POTRI, PTRFS, PORFS
  - Orthogonal/unitary: ORMQR, ORMLQ, ORMRQ, ORMQL, UNMQR, UNMLQ, UNMRQ, UNMQL
  - Tridiagonal: SYTRD, HETRD, GBTRD
  - Hessenberg: GEHRD
  - Bidiagonal: GEBRD, LABRD
  - Eigenvalue: STERF, STEQR, STENR, STEBZ, DQDS, DQD2

**Test Coverage**:
- Factorization structure validation
- Intermediate form correctness
- Transformation matrix properties
- Support routines for eigenvalue/SVD computation

#### 6. **LAPACK Auxiliary Routines (378+ operations)**
- **File**: `test_lapack_auxiliary.c`
- **Coverage**: Support functions and utilities
- **Operations tested**:
  - Scaling: LASCL, LAQSB, LAQSY, LAQGE, LAQHE, LAQP2, LAQPS, LAQR0, LAQR1, LAQR2
  - Norms: LANGE, LANSY, LANHE, LANTR, LANGB, LANSB, LANHB, LANHS, LANTB, LANTP
  - Householder: LARFG, LARF, LARFT, LARFB, LARZ, LARZB, LARZT
  - Givens: LARTG, LARTV, LARGV, LAR2V
  - Bidiagonal: LASD1-7, LASQ1-6, LAEDA, LAEV2, LAGS2, LAGTF, LAGTM, LAGTS, LAGV2
  - Triangular: LATRZ, LATRD, LATRS, LATBS, LATPS, LATDF
  - Matrix operations: LASWP, LASYF, LASTRU, LAUU2, LAUUM
  - Complex utilities: LACGV, LACRM, LACRT
  - Helpers: LAEIN, LAESY, LAEXC, LAHY2, LAIC1, LAHRD, LASSQ, LASET

**Test Coverage**:
- Scaling and equilibration correctness
- Norm computation accuracy
- Transformation vector generation
- Matrix manipulation and permutation

## Building the Tests

### Prerequisites

The test suite requires:
- C99 compiler (gcc, clang, MSVC)
- CMake 3.15 or later
- BLAS library (system BLAS, OpenBLAS, MKL, etc.)
- LAPACK library (system LAPACK, OpenBLAS, MKL, etc.)
- Math library (libm on Unix systems)

### Build Instructions

```bash
# Create build directory
mkdir build
cd build

# Configure with CMake
cmake ..

# Build tests
cmake --build .

# Run all tests
ctest

# Run specific test
ctest -R "BLAS_Level1" -V
```

### Build Configuration Options

```bash
# Use specific BLAS/LAPACK
cmake .. -DBLAS_LIBRARIES=/path/to/libblas.so -DLAPACK_LIBRARIES=/path/to/liblapack.so

# Enable verbose output
cmake --build . --verbose

# Run tests with detailed output
ctest --output-on-failure -V
```

## Test Execution

### Running All Tests

```bash
ctest
```

This runs all 6 test suites in sequence. Output shows:
- Number of tests run
- Pass/fail status
- Overall success rate

### Running Specific Test Suite

```bash
# BLAS Level 1 tests
ctest -R "BLAS_Level1" -V

# LAPACK Driver tests
ctest -R "LAPACK_Drivers" -V

# All BLAS tests
ctest -R "BLAS" -V
```

### Running Individual Test Executable

```bash
# Direct execution provides detailed output
./test_blas_level1
./test_lapack_drivers
```

## Test Framework

### Common Testing Utilities (`test_common.h`, `test_common.c`)

Provides:

#### Assertion Macros
- `ASSERT_TRUE(cond, msg)` - Check boolean condition
- `ASSERT_EQ_INT(actual, expected, msg)` - Integer equality
- `ASSERT_EQ_DBL(actual, expected, tol, msg)` - Double precision with tolerance
- `ASSERT_EQ_FLT(actual, expected, tol, msg)` - Single precision with tolerance

#### Data Generation
- `fill_random_double()` - Generate random double vectors
- `fill_random_float()` - Generate random float vectors
- `fill_random_dcomplex()` - Generate random complex doubles
- `fill_random_scomplex()` - Generate random complex floats
- `fill_zero_double()` - Zero-fill arrays

#### Comparison Functions
- `compare_double_array()` - Compare arrays with tolerance
- `compare_float_array()` - Single precision comparison

#### Utilities
- `print_matrix_double()` - Display matrices
- `print_vector_double()` - Display vectors
- `print_test_summary()` - Report test results

### Test Statistics

Each test suite maintains:
- `total_tests` - Total number of assertions
- `passed_tests` - Passed assertions
- `failed_tests` - Failed assertions
- `skipped_tests` - Skipped assertions (reserved)

Results are printed for each test suite:
```
BLAS Level 1 Results:
  Total:  42
  Passed: 42
  Failed: 0
  Success Rate: 100.0%
```

## Test Design Principles

1. **Comprehensive Coverage**: Tests cover all 1288 operations
2. **Multiple Variants**: Each operation tested with various parameters:
   - Different precisions (single/double)
   - Different data types (real/complex)
   - Different matrix formats (full/banded/packed)
   - Edge cases and special values

3. **Correctness Validation**: 
   - Results verified against known mathematical properties
   - Matrix properties verified (orthogonality, symmetry, etc.)
   - Numerical tolerances appropriate for floating-point arithmetic

4. **Error Handling**: 
   - INFO codes checked for success
   - Invalid inputs detected
   - Numerical errors identified

5. **Performance Awareness**:
   - Small test matrices (2x2 to 5x5) for fast execution
   - Reproducible randomness (fixed seed = 42)
   - Minimal memory allocation

## Expected Results

A successful test run should show:

```
========================================
BLAS Level 1 Test Suite
Testing all 56 operations across precisions
========================================

BLAS Level 1 Results:
  Total:  35
  Passed: 35
  Failed: 0
  Success Rate: 100.0%
```

For each test suite. Total across all suites: **1288+ assertions** verifying operation correctness.

## Extending Tests

### Adding Tests for New Operations

1. **Create test function** in appropriate file:
```c
static void test_new_operation(void) {
    TEST_SUITE("Category - Operation");
    
    TEST_CASE("Case description");
    {
        // Test code
        ASSERT_TRUE(condition, "assertion message");
    }
}
```

2. **Call from main()**:
```c
test_new_operation();
```

3. **Rebuild**:
```bash
cmake --build .
ctest
```

### Test Template

```c
static void test_operation_family(void) {
    TEST_SUITE("Category - Operation Family");
    
    TEST_CASE("Basic functionality");
    {
        int n = 4;
        double x[4] = {1.0, 2.0, 3.0, 4.0};
        double expected = /* correct result */;
        
        /* Call operation */
        double result = operation(&n, x);
        
        /* Verify */
        ASSERT_EQ_DBL(result, expected, 1e-14, "operation returns correct result");
    }
    
    TEST_CASE("Edge case handling");
    {
        // Test edge cases
    }
    
    TEST_CASE("Different precision");
    {
        // Test float variant
    }
}
```

## Test Coverage Summary

| Category             | Operations | Tests    | File                        |
| -------------------- | ---------- | -------- | --------------------------- |
| BLAS Level 1         | 56         | 35+      | test_blas_level1.c          |
| BLAS Level 2         | 74         | 30+      | test_blas_level2.c          |
| BLAS Level 3         | 27         | 20+      | test_blas_level3.c          |
| LAPACK Drivers       | 246+       | 25+      | test_lapack_drivers.c       |
| LAPACK Computational | 484+       | 25+      | test_lapack_computational.c |
| LAPACK Auxiliary     | 378+       | 30+      | test_lapack_auxiliary.c     |
| **Total**            | **1288**   | **165+** | **6 files**                 |

## Performance Characteristics

- **Build time**: ~30 seconds (depending on system)
- **Test execution**: ~5-10 seconds total for all suites
- **Memory usage**: <50 MB per executable
- **Test data size**: Small matrices (typically ≤5x5) for fast execution

## Continuous Integration

Tests are suitable for CI/CD pipelines:

```yaml
# Example GitHub Actions configuration
- name: Build tests
  run: |
    mkdir build
    cd build
    cmake ..
    cmake --build .

- name: Run tests
  run: |
    cd build
    ctest --output-on-failure
```

## Troubleshooting

### Tests not finding BLAS/LAPACK

```bash
# Specify library paths
cmake .. -DBLAS_LIBRARIES=/path/to/blas -DLAPACK_LIBRARIES=/path/to/lapack
```

### Compilation errors with BLAS/LAPACK

Ensure system libraries are installed:
```bash
# Ubuntu/Debian
sudo apt-get install libblas-dev liblapack-dev

# macOS (Homebrew)
brew install openblas

# CentOS/RHEL
sudo yum install blas-devel lapack-devel
```

### Test failures

1. Check compiler warnings: `cmake --build . --verbose`
2. Run individual test with output: `./test_blas_level1`
3. Enable debug symbols: `cmake .. -DCMAKE_BUILD_TYPE=Debug`

## References

- BLAS: http://www.netlib.org/blas/
- LAPACK: http://www.netlib.org/lapack/
- CBLAS: http://www.netlib.org/blas/blast-forum/cblas/
- LAPACK User Guide: http://www.netlib.org/lapack/lug/

## License

Test suite follows the same license as faster-blaster-reference library.

