# Fortran Calling Convention for Complex Numbers

## Issue

LAPACK is originally written in Fortran and uses Fortran calling conventions for passing complex numbers. This creates compatibility challenges when interfacing with C/C++.

## How Fortran Passes Complex Numbers

### BLAS Level 1-3 (Working)
The BLAS complex functions use **struct-based complex types** defined in `include/blas_complex.h`:

```c
typedef struct {
    float real;
    float imag;
} float_complex;

typedef struct {
    double real;
    double imag;
} double_complex;
```

These work directly on both MSVC C17 and GCC/Clang because they don't rely on C99's `_Complex` keyword.

### LAPACK Complex Functions (Excluded)
LAPACK Fortran complex functions pass complex numbers differently:
- As **arrays of interleaved real and imaginary parts**
- As `double*` or `float*` pointers in C
- Example: array element `c[i]` represents a complex number where:
  - `c[2*i]` = real part
  - `c[2*i + 1]` = imaginary part

## Solution Implemented

Helper functions in `include/blas_complex.h` handle the conversion:

```c
/* Convert from Fortran representation to struct-based complex */
static inline double_complex fortran_to_double_complex(double *ptr) {
    return complex_double_make(ptr[0], ptr[1]);
}

/* Convert from struct-based complex back to Fortran representation */
static inline void double_complex_to_fortran(double_complex c, double *ptr) {
    ptr[0] = c.real;
    ptr[1] = c.imag;
}
```

## How to Fix Complex LAPACK Functions

### Current Status
- **Enabled**: 719 operations
  - BLAS L1: All operations (including complex)
  - BLAS L2: All operations (including complex)
  - BLAS L3: All operations (including complex)
  - LAPACK Drivers: Real-only (70+)
  - LAPACK Computational: Real-only (400+)

- **Excluded**: ~200+ complex LAPACK functions in `src/lapack/drivers/*` and `src/lapack/computational/*` (c*, z* prefixed)

### How to Enable Complex LAPACK

1. **Restore Original Source Files**
   - Many files were corrupted during development
   - Re-download or restore from original BLAS/LAPACK distribution

2. **For Each Complex LAPACK File** (pattern: `c*.c`, `z*.c`):

   **Before:**
   ```c
   void ztrfs_(char* uplo, char* trans, char* diag, int* n, int* nrhs, 
               double_complex *a,    // ← WRONG: Direct struct pointer
               int* lda, double_complex *b, int* ldb, 
               double_complex *x, int* ldx, double* ferr, double* berr, 
               double* work, int* lwork, int* info)
   ```

   **After:**
   ```c
   #include "blas_complex.h"
   
   void ztrfs_(char* uplo, char* trans, char* diag, int* n, int* nrhs, 
               double *a,     // ← CORRECT: Raw array from Fortran
               int* lda, double *b, int* ldb, 
               double *x, int* ldx, double* ferr, double* berr, 
               double* work, int* lwork, int* info)
   {
       // Convert Fortran complex arrays to struct-based
       double_complex *ac = (double_complex *)a;
       double_complex *bc = (double_complex *)b;
       double_complex *xc = (double_complex *)x;
       double_complex *workc = (double_complex *)work;
       
       // Implementation using struct-based complex types
       // ...
   }
   ```

3. **Update CMakeLists.txt** to include complex LAPACK files:
   ```cmake
   # Remove these lines to enable complex LAPACK:
   list(FILTER LAPACK_DRIVER_SOURCES EXCLUDE REGEX "(^|/)([cz])[a-z0-9_]*\\.c$")
   list(FILTER LAPACK_COMP_SOURCES EXCLUDE REGEX "(^|/)([cz])[a-z0-9_]*\\.c$")
   ```

## Testing

After enabling complex LAPACK:
```bash
cd build
cmake .. -G "Visual Studio 17 2022"
cmake --build . --config Release
```

Should compile cleanly with 0 errors and produce a complete BLAS/LAPACK reference library.

## References

- BLAS specification: http://www.netlib.org/blas/
- LAPACK documentation: http://www.netlib.org/lapack/
- Fortran-C interoperability: ISO/IEC 1539-2:2010 (Fortran 2008 Interop)

