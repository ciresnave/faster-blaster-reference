#ifndef BLAS_LAPACK_REFERENCE_H
#define BLAS_LAPACK_REFERENCE_H

#include "fbr_export.h"           /* FBR_EXPORT: dllexport/dllimport/visibility */
#include "blas_attributes.h"      /* C23 compiler optimization hints */
#include "blas_complex.h"         /* Complex type definitions */
#include "lapack_forward_decls.h" /* Forward declarations for LAPACK functions */
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * BLAS/LAPACK Reference Implementation - Master Header
 *
 * Portable, high-precision reference implementations of BLAS and LAPACK operations.
 * Emphasis on correctness over performance.
 *
 * This master header consolidates all BLAS implementations across three levels:
 * - BLAS Level 1: Vector operations (88 operations including extensions)
 * - BLAS Level 2: Matrix-vector operations (170+ operations)
 * - BLAS Level 3: Matrix-matrix operations (60+ operations)
 *
 * Total: 300+ reference implementations for comprehensive testing and validation.
 *
 * All implementations follow consistent patterns:
 * - Pure C11/C23 code (no assembly, no SIMD)
 * - IEEE 754 compliant floating-point arithmetic
 * - Support for all four data types: S (float), D (double), C (complex float), Z (complex double)
 * - Stride support for non-contiguous memory layouts
 * - Edge case handling (n<=0, zero scalars, etc.)
 * - Comprehensive test coverage provided separately
 */

/* ====================================================================
   Include BLAS Implementation Headers by Level
   ==================================================================== */

#include "blas_l1_reference.h" /* BLAS Level 1: Vector Operations (88 ops) */
#include "blas_l2_reference.h" /* BLAS Level 2: Matrix-Vector Ops (170+ ops) */
#include "blas_l3_reference.h" /* BLAS Level 3: Matrix-Matrix Ops (60+ ops) */

/* ====================================================================
   BLAS Level 1: Vector Operations
   ==================================================================== */

/*
 * Level 1 includes 88 reference implementations:
 *
 * AXPY family: saxpy, daxpy, caxpy, zaxpy (vector addition with scaling)
 * COPY family: scopy, dcopy, ccopy, zcopy (vector copy)
 * DOT family: sdot, ddot, cdotu, cdotc, zdotu, zdotc (dot products)
 * SCAL family: sscal, dscal, cscal, zscal, csscal, zdscal (scaling)
 * SWAP family: sswap, dswap, cswap, zswap (vector swap)
 * NRM2 family: snrm2, dnrm2, scnrm2, dznrm2 (Euclidean norm)
 * ASUM family: sasum, dasum, scasum, dzasum (absolute value sum)
 * AMAX family: isamax, idamax, icamax, izamax (index of max absolute value)
 * ROT family: srot, drot, crot, zrot, csrot, zdrot (Givens rotations)
 * ROTG family: srotg, drotg, crotg, zrotg (generate Givens rotations)
 * ROTM family: srotm, drotm (modified Givens rotations)
 * ROTMG family: srotmg, drotmg (generate modified Givens rotations)
 * Plus extensions: batch, stride, mask, max, min, sum, product, range, vec_op
 */

/* ====================================================================
   BLAS Level 2: Matrix-Vector Operations
   ==================================================================== */

/*
 * Level 2 includes 170+ reference implementations:
 *
 * GEMV: s/d/c/z gemv (general matrix-vector multiply)
 * GER: s/d ger, c/z geru/gerc (general rank-1 update)
 * HEMV: c/z hemv (Hermitian matrix-vector multiply)
 * HBMV: c/z hbmv (Hermitian banded matrix-vector multiply)
 * HPMV: c/z hpmv (Hermitian packed matrix-vector multiply)
 * HER: c/z her (Hermitian rank-1 update)
 * HPMV: c/z hpmv (Hermitian packed matrix-vector multiply)
 * HPR: c/z hpr (Hermitian packed rank-1 update)
 * HER2: c/z her2 (Hermitian rank-2 update)
 * HPR2: c/z hpr2 (Hermitian packed rank-2 update)
 * SYMV: s/d/c/z symv (symmetric matrix-vector multiply)
 * SBMV: s/d sbmv (symmetric banded matrix-vector multiply)
 * SPMV: s/d spmv (symmetric packed matrix-vector multiply)
 * SYR: s/d/c/z syr (symmetric rank-1 update)
 * SPR: s/d spr (symmetric packed rank-1 update)
 * SYR2: s/d/c/z syr2 (symmetric rank-2 update)
 * SPR2: s/d spr2 (symmetric packed rank-2 update)
 * TRMV: s/d/c/z trmv (triangular matrix-vector multiply)
 * TBMV: s/d/c/z tbmv (triangular banded matrix-vector multiply)
 * TPMV: s/d/c/z tpmv (triangular packed matrix-vector multiply)
 * TRSV: s/d/c/z trsv (triangular solve)
 * TBSV: s/d/c/z tbsv (triangular banded solve)
 * TPSV: s/d/c/z tpsv (triangular packed solve)
 * GBMV: s/d/c/z gbmv (general banded matrix-vector multiply)
 */

/* ====================================================================
   BLAS Level 3: Matrix-Matrix Operations
   ==================================================================== */

/*
 * Level 3 includes 60+ reference implementations:
 *
 * GEMM: s/d/c/z gemm (general matrix-matrix multiply)
 * HEMM: c/z hemm (Hermitian matrix-matrix multiply)
 * SYMM: s/d/c/z symm (symmetric matrix-matrix multiply)
 * HERK: c/z herk (Hermitian rank-k update)
 * SYRK: s/d/c/z syrk (symmetric rank-k update)
 * HER2K: c/z her2k (Hermitian rank-2k update)
 * SYR2K: s/d/c/z syr2k (symmetric rank-2k update)
 * TRMM: s/d/c/z trmm (triangular matrix-matrix multiply)
 * TRSM: s/d/c/z trsm (triangular matrix solve)
 * Plus batched variants for common operations
 */

#ifdef __cplusplus
}
#endif

#endif /* BLAS_LAPACK_REFERENCE_H */

