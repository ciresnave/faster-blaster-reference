/**
 * @file lapack_cblas_wrappers.h
 * @brief Formerly contained cblas_* wrapper declarations for LAPACK operations.
 *
 * All cblas_* wrappers have been removed per project convention:
 * LAPACK operations export only Fortran-style *_ names.
 * faster-blaster generates cblas_* wrappers at DLL load time via conv_thunks.c.
 */

#ifndef LAPACK_CBLAS_WRAPPERS_H
#define LAPACK_CBLAS_WRAPPERS_H

#include "fbr_export.h"
#include "blas_complex.h"

#ifdef __cplusplus
extern "C" {
#endif

/* All cblas_* declarations removed - LAPACK exports *_ convention only */

#ifdef __cplusplus
}
#endif

#endif /* LAPACK_CBLAS_WRAPPERS_H */