#ifndef LAPACK_REFERENCE_H
#define LAPACK_REFERENCE_H

/* Include our custom math library FIRST to avoid Windows SDK includes */
#include "complex_math_builtins.h"

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * LAPACK Reference Implementation
 * 
 * Portable, high-precision reference implementations of LAPACK operations.
 * Emphasis on correctness over performance.
 */

/* ====================================================================
   LAPACK Drivers (220 operations)
   ==================================================================== */

// Linear Systems:
// SGESV / DGESV  - General linear system
// SSYSV / DSYSV  - Symmetric linear system
// SHESV / ZHESV  - Hermitian linear system
// SGESV_BATCH    - Batch general linear system
// ... (220 operations total)

/* ====================================================================
   LAPACK Computational Routines (491 operations)
   ==================================================================== */

// Factorizations:
// SGETRF / DGETRF - LU factorization
// SPOTRF / DPOTRF - Cholesky factorization
// SGEQRF / DGEQRF - QR factorization
// SGETRS / DGETRS - Solve after LU
// SPOTRS / DPOTRS - Solve after Cholesky
// ... (491 operations total)

/* ====================================================================
   LAPACK Auxiliary Routines (380 operations)
   ==================================================================== */

// Utility operations:
// SLARF / DLARF   - Apply Householder reflection
// SLARFG / DLARFG - Generate Householder reflection
// SLANGE / DLANGE - Matrix norm
// SLANSY / DLANSY - Symmetric matrix norm
// ... (380 operations total)

#ifdef __cplusplus
}
#endif

#endif /* LAPACK_REFERENCE_H */
