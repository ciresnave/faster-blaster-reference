/**
 * @file precision_dispatch.h
 * @brief Dispatcher function pointers for precision-aware operations
 *
 * Phase 0 Day 3: Dynamic dispatch mechanism for standard-precision and arbitrary-precision paths
 */

#ifndef BLAS_REFERENCE_PRECISION_DISPATCH_H
#define BLAS_REFERENCE_PRECISION_DISPATCH_H

#include "precision_types.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @typedef fb_saxpy_fn_t
 * @brief Function pointer type for SAXPY (y := a*x + y)
 *
 * Enables dispatch between:
 * - Standard IEEE 754 float path (fast)
 * - Arbitrary-precision MPFR path (accurate)
 */
typedef void (*fb_saxpy_fn_t)(const int *n,      /* Vector length */
                              const void *alpha, /* Scalar (pointer to float or mpfr_t) */
                              const void *x,     /* Input vector (pointer array) */
                              const int *incx,   /* X stride */
                              void *y,           /* Output vector (pointer array) */
                              const int *incy    /* Y stride */
);

/**
 * @typedef fb_scopy_fn_t
 * @brief Function pointer type for SCOPY (y := x)
 */
typedef void (*fb_scopy_fn_t)(const int *n,    /* Vector length */
                              const void *x,   /* Input vector */
                              const int *incx, /* X stride */
                              void *y,         /* Output vector */
                              const int *incy  /* Y stride */
);

/**
 * @typedef fb_sscal_fn_t
 * @brief Function pointer type for SSCAL (x := a*x)
 */
typedef void (*fb_sscal_fn_t)(const int *n,      /* Vector length */
                              const void *alpha, /* Scalar multiplier */
                              void *x,           /* In/out vector */
                              const int *incx    /* X stride */
);

/**
 * @typedef fb_sdot_fn_t
 * @brief Function pointer type for SDOT (dot := x^T * y)
 */
typedef float (*fb_sdot_fn_t)(const int *n,    /* Vector length */
                              const void *x,   /* First vector */
                              const int *incx, /* X stride */
                              const void *y,   /* Second vector */
                              const int *incy  /* Y stride */
);

/**
 * @typedef fb_snrm2_fn_t
 * @brief Function pointer type for SNRM2 (norm := ||x||_2)
 */
typedef float (*fb_snrm2_fn_t)(const int *n,   /* Vector length */
                               const void *x,  /* Input vector */
                               const int *incx /* X stride */
);

/**
 * @struct fb_blas_dispatcher_t
 * @brief Dispatcher table for BLAS operations across precision types
 *
 * Allows seamless switching between standard and arbitrary-precision paths
 * Example:
 *   fb_blas_dispatcher_t* disp = fb_dispatcher_get_for_precision(PRECISION_FLOAT);
 *   disp->saxpy(n, alpha, x, incx, y, incy);  // Uses IEEE 754 float
 *
 * vs
 *
 *   fb_blas_dispatcher_t* disp = fb_dispatcher_get_for_precision(PRECISION_ARBITRARY);
 *   disp->saxpy(n, alpha, x, incx, y, incy);  // Uses MPFR arbitrary-precision
 */
typedef struct {
    fb_saxpy_fn_t saxpy;
    fb_scopy_fn_t scopy;
    fb_sscal_fn_t sscal;
    fb_sdot_fn_t sdot;
    fb_snrm2_fn_t snrm2;
} fb_blas_dispatcher_t;

/**
 * @brief Get dispatcher for a given precision
 *
 * Returns function pointers appropriate for the precision:
 * - PRECISION_FLOAT: IEEE 754 float implementations (fast)
 * - PRECISION_DOUBLE: IEEE 754 double implementations (fast)
 * - PRECISION_ARBITRARY: MPFR implementations (accurate, slower)
 *
 * @param prec Target precision
 * @return Dispatcher table with appropriate function pointers
 */
fb_blas_dispatcher_t *fb_dispatcher_get_for_precision(fb_precision_t prec);

/**
 * @brief Get current active dispatcher
 *
 * Uses fb_precision_get() to determine active precision
 *
 * @return Current dispatcher table
 */
fb_blas_dispatcher_t *fb_dispatcher_get_current(void);

/**
 * @brief Register custom implementations
 *
 * Allows external libraries or hand-tuned kernels to register optimized paths
 * Example: Register SIMD-optimized SAXPY for PRECISION_FLOAT
 *
 * @param prec Precision type
 * @param dispatcher Dispatcher table with custom implementations
 * @return Previous dispatcher (to restore later)
 */
fb_blas_dispatcher_t *fb_dispatcher_register(fb_precision_t prec, const fb_blas_dispatcher_t *dispatcher);

/**
 * @brief Reset dispatcher to default implementation
 *
 * @param prec Precision type
 */
void fb_dispatcher_reset(fb_precision_t prec);

/**
 * @brief Dispatcher error handling
 *
 * Called when operation not supported for given precision
 *
 * @param precision_name Name of precision (e.g., "float", "arbitrary")
 * @param operation_name Name of operation (e.g., "saxpy")
 * @return Status code (negative = error)
 */
int fb_dispatcher_operation_not_supported(const char *precision_name, const char *operation_name);

#ifdef __cplusplus
}
#endif

#endif // BLAS_REFERENCE_PRECISION_DISPATCH_H

