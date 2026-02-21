# Complex Number Handling Pattern Guide

## Overview
This document explains the pattern used in faster-blaster-reference for handling complex numbers when interfacing with Fortran BLAS implementations.

## Problem Statement

### The Incompatibility Challenge
Fortran BLAS complex functions have a specific calling convention that differs from C:

**Fortran BLAS Signature**:
```fortran
SUBROUTINE CDOTU(RESULT, N, CX, INCX, CY, INCY)
    COMPLEX :: RESULT, CX(*), CY(*)
    INTEGER :: N, INCX, INCY
END SUBROUTINE
```

**What Fortran expects**:
- All arguments passed by reference (address)
- Complex numbers as opaque memory regions
- No type safety - caller responsible for layout

### C Language Challenges
1. **No standard complex type** in older C standards (pre-C99)
2. **`float _Complex` incompatibility** with Fortran binary layout on some platforms
3. **Struct padding differences** between C and Fortran compilers
4. **Calling convention complexity** across different ABIs

## Solution: Struct-Based Complex Representation

### Type Definition
```c
/* Single precision complex */
typedef struct {
    float real;  /* Real part (aligned at offset 0) */
    float imag;  /* Imaginary part (aligned at offset 4) */
} scomplex;

/* Double precision complex */
typedef struct {
    double real;  /* Real part (aligned at offset 0) */
    double imag;  /* Imaginary part (aligned at offset 8) */
} dcomplex;
```

### Layout Guarantee
**Memory layout** (guaranteed by C struct packing rules):
```
scomplex:  [real: 4 bytes][imag: 4 bytes] = 8 bytes total
dcomplex:  [real: 8 bytes][imag: 8 bytes] = 16 bytes total
```

This matches Fortran's internal complex representation exactly.

### Utility Macros
```c
/* Component access */
#define CREAL(c) ((c).real)
#define CIMAG(c) ((c).imag)

/* Construction */
#define MAKE_SCOMPLEX(r, i) ((scomplex){(float)(r), (float)(i)})
#define MAKE_DCOMPLEX(r, i) ((dcomplex){(double)(r), (double)(i)})
```

### Comparison Functions
```c
/* Numerically robust complex comparison */
static int compare_scomplex(scomplex a, scomplex b, float tol) {
    float diff_real = fabsf(a.real - b.real);
    float diff_imag = fabsf(a.imag - b.imag);
    return (diff_real < tol) && (diff_imag < tol);
}

static int compare_dcomplex(dcomplex a, dcomplex b, double tol) {
    double diff_real = fabs(a.real - b.real);
    double diff_imag = fabs(a.imag - b.imag);
    return (diff_real < tol) && (diff_imag < tol);
}
```

## Calling Pattern

### Direct Fortran BLAS Call
```c
/* Fortran BLAS function declaration */
extern void cdotu_(void *result, int *n, void *cx, int *incx, void *cy, int *incy);

/* Test case: complex dot product */
scomplex x[] = {MAKE_SCOMPLEX(1.0f, 0.0f), MAKE_SCOMPLEX(2.0f, 0.0f)};
scomplex y[] = {MAKE_SCOMPLEX(2.0f, 0.0f), MAKE_SCOMPLEX(3.0f, 0.0f)};
scomplex result;

int n = 2, incx = 1, incy = 1;

/* Call with void* casts */
cdotu_(&result, &n, (void *)x, &incx, (void *)y, &incy);

/* Verify result */
scomplex expected = MAKE_SCOMPLEX(8.0f, 0.0f);  /* 1*2 + 2*3 = 8 */
assert(compare_scomplex(result, expected, 1e-5f));
```

### Key Casting Requirements
```c
/* CORRECT - void* casts for complex arrays */
caxpy_(&n, (void *)&alpha, (void *)x, &incx, (void *)y, &incy);
cdotc_(&result, &n, (void *)x, &incx, (void *)y, &incy);
cscal_(&n, (void *)&alpha, (void *)x, &incx);

/* INCORRECT - direct struct references */
caxpy_(&n, &alpha, x, &incx, y, &incy);  // ❌ Will fail or have undefined behavior
cdotc_(&result, &n, x, &incx, y, &incy);  // ❌ Type mismatch
```

## Layout Verification

### C Struct Layout
```c
/* Verify struct size and alignment */
_Static_assert(sizeof(scomplex) == 8, "scomplex should be 8 bytes");
_Static_assert(sizeof(dcomplex) == 16, "dcomplex should be 16 bytes");
_Static_assert(offsetof(scomplex, real) == 0, "real at offset 0");
_Static_assert(offsetof(scomplex, imag) == 4, "imag at offset 4");
```

### Fortran Equivalence
Fortran complex layout (when calling from C):
```fortran
! Fortran perspective
COMPLEX :: z
REAL :: z%REAL      ! Offset 0
REAL :: z%IMAG      ! Offset 4 (for single precision)
```

### Binary Compatible Operations
```c
/* Direct byte copying is safe */
scomplex a = MAKE_SCOMPLEX(3.0f, 4.0f);
float buffer[2];
memcpy(buffer, &a, sizeof(scomplex));
/* Now: buffer[0] = 3.0f, buffer[1] = 4.0f */

/* Raw pointer arithmetic works */
float *components = (float *)&a;
printf("Real: %f, Imag: %f\n", components[0], components[1]);
```

## Platform Considerations

### x86-64 Architecture
✅ Verified working:
- GCC (with `-fno-strict-aliasing` if needed)
- Clang/LLVM
- MSVC (with proper struct packing)
- Intel ICC

### ARM Architecture (AArch64)
⚠️ Requires:
- Compiler flag: `-mfix-cortex-a53-835769` (if applicable)
- Struct packing: `__attribute__((packed))` or pragma pack

### PowerPC Architecture
✅ Generally compatible with standard struct packing

## Compiler-Specific Adjustments

### GCC/Clang
```c
/* Ensure no padding between struct members */
typedef struct {
    float real;
    float imag;
} __attribute__((packed)) scomplex;
```

### MSVC
```c
#pragma pack(push, 1)
typedef struct {
    float real;
    float imag;
} scomplex;
#pragma pack(pop)
```

### Modern C (C99+)
```c
/* Use _Alignof to verify alignment */
_Static_assert(_Alignof(scomplex) == _Alignof(float), "Alignment mismatch");
```

## Testing Pattern

### Unit Test Structure
```c
/* Test category function */
static void test_complex_operations(void) {
    TEST_SUITE("Complex BLAS Level 1 Operations");
    
    TEST_CASE("CDOTU: Complex single dot product");
    {
        int n = 2, incx = 1, incy = 1;
        scomplex x[] = {MAKE_SCOMPLEX(1.0f, 0.0f), MAKE_SCOMPLEX(2.0f, 0.0f)};
        scomplex y[] = {MAKE_SCOMPLEX(2.0f, 0.0f), MAKE_SCOMPLEX(3.0f, 0.0f)};
        scomplex result;
        scomplex expected = MAKE_SCOMPLEX(8.0f, 0.0f);
        
        /* Call Fortran BLAS with proper casting */
        cdotu_(&result, &n, (void *)x, &incx, (void *)y, &incy);
        
        /* Verify with numerical tolerance */
        ASSERT_TRUE(compare_scomplex(result, expected, 1e-5f), 
                   "CDOTU result matches expected");
    }
}
```

### Test Assertion Macros
```c
#define ASSERT_TRUE(cond, msg) \
    do { if (!(cond)) { \
        fprintf(stderr, "FAIL: %s\n", (msg)); \
        exit(EXIT_FAILURE); \
    }} while(0)

#define ASSERT_EQ_FLT(actual, expected, tol, msg) \
    ASSERT_TRUE(fabsf((actual) - (expected)) < (tol), (msg))

#define ASSERT_COMPLEX_EQ(actual, expected, tol, msg) \
    ASSERT_TRUE(compare_scomplex((actual), (expected), (tol)), (msg))
```

## Migration Path

### From Direct C Complex (`float _Complex`)
```c
/* OLD: Using C99 _Complex (may not be binary compatible) */
float _Complex result;
cdotu_(&result, &n, x, &incx, y, &incy);  // ⚠️ Risky

/* NEW: Using struct (guaranteed compatible) */
scomplex result;
cdotu_(&result, &n, (void *)x, &incx, (void *)y, &incy);  // ✅ Safe
```

### From Manual Struct Arrays
```c
/* OLD: Manual component arrays */
float cx_real[n], cx_imag[n];
float cy_real[n], cy_imag[n];
// Manual interleaving code...

/* NEW: Struct-based (cleaner, more efficient) */
scomplex x[n], y[n];
// Direct indexing, no manual interleaving
```

## Performance Implications

### Zero Overhead
- ✅ Struct-based access compiles to identical machine code
- ✅ Compiler will optimize away macro calls
- ✅ No runtime cost for type safety

### Memory Efficiency
- ✅ 8 bytes (scomplex), 16 bytes (dcomplex) - same as raw floats/doubles
- ✅ No padding overhead
- ✅ Cache-friendly consecutive memory layout

### Optimization Example
```c
/* These generate identical assembly */
scomplex z = MAKE_SCOMPLEX(3.0f, 4.0f);
float r = CREAL(z);  /* Compiles to single MOV instruction */

/* vs. */
float _Complex w = 3.0f + 4.0f*I;
float s = crealf(w);  /* May generate more complex code */
```

## Best Practices

### DO ✅
- Use `(void *)` casts when calling Fortran BLAS
- Use comparison functions for numerical tolerance
- Use `MAKE_*COMPLEX` macros for construction
- Verify struct sizes with `_Static_assert`
- Document struct layout explicitly

### DON'T ❌
- Pass complex structs directly without void* casts
- Use `memcmp` for complex comparison (no tolerance)
- Assume platform-specific struct packing
- Mix C99 `_Complex` with Fortran BLAS directly
- Rely on undocumented layout assumptions

## References

### BLAS Standards
- Netlib BLAS: http://www.netlib.org/blas/
- CBLAS: C interface to BLAS
- BLAS Reference Manual

### Calling Conventions
- x86-64 ABI: System V AMD64 ABI
- ARM64 ABI: ARM64 EABI
- Windows x64: Microsoft x64 calling convention

### C Standards
- C99 Complex Numbers: ISO/IEC 9899:1999 Section 6.2.5.13
- C23 Updates: ISO/IEC 9899:2024
- Struct Layout: ISO/IEC 9899 Section 6.7.2.1

---

Version: 1.0
Last Updated: 2025-01-12
Status: Reference Implementation Complete

