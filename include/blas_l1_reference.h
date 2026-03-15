/**
 * @file blas_l1_reference.h
 * @brief BLAS Level 1: Vector Operations Reference Implementation
 *
 * Includes all reference implementations of BLAS Level 1 operations.
 * These are pure C23 implementations prioritizing correctness and clarity.
 *
 * BLAS Level 1 operations: 56 standard operations
 * - S prefix: Single precision (float)
 * - D prefix: Double precision (double)
 * - C prefix: Complex single precision (float _Complex)
 * - Z prefix: Complex double precision (double _Complex)
 * - I prefix: Integer index operations (ISAMAX, IDAMAX, ICAMAX, IZAMAX)
 *
 * Operations:
 * - AXPY: y := alpha*x + y (vector addition with scaling)
 * - ASUM: Sum of absolute values
 * - COPY: Copy vector
 * - DOT: Dot product
 * - NRM2: Euclidean norm
 * - SCAL: Scale vector
 * - SWAP: Swap vectors
 * - ROT/ROTG/ROTM: Givens rotations
 * - And many more...
 *
 * Extensions included:
 * - Batch operations (vectorized loops)
 * - Stride operations (non-unit stride variants)
 * - Mask operations (conditional operations)
 * - Reduction operations (sum, min, max, product)
 * - Range operations (generate ranges)
 */

#ifndef BLAS_L1_REFERENCE_H
#define BLAS_L1_REFERENCE_H

#include "blas_attributes.h"
#include "blas_complex.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ====================================================================
   BLAS Level 1 - Single Precision (S prefix)
   ==================================================================== */

/* AXPY operations */

/* COPY operations */

/* DOT product operations */
FBR_EXPORT float cblas_sdot(int n, const float *x, int incx, const float *y, int incy); /* CBLAS */
FBR_EXPORT float cblas_sdsdot(int n, float b, const float *x, int incx, const float *y, int incy); /* CBLAS */

/* ASUM operations */
FBR_EXPORT float cblas_sasum(int n, const float *x, int incx); /* CBLAS */

/* NRM2 operations */
FBR_EXPORT float cblas_snrm2(int n, const float *x, int incx); /* CBLAS */

/* AMAX operations */
FBR_EXPORT int cblas_isamax(int n, const float *x, int incx); /* CBLAS - 0-based index */

/* SCAL operations */

/* SWAP operations */
FBR_EXPORT void cblas_saxpy(int n, float alpha, const float *x, int incx, float *y, int incy); /* CBLAS */
FBR_EXPORT void cblas_scopy(int n, const float *x, int incx, float *y, int incy); /* CBLAS */
FBR_EXPORT void cblas_sscal(int n, float alpha, float *x, int incx); /* CBLAS */
FBR_EXPORT void cblas_sswap(int n, float *x, int incx, float *y, int incy); /* CBLAS */

/* ROT operations */

/* ROT wrappers - SROT */
FBR_EXPORT void cblas_srot(int n, float *x, int incx, float *y, int incy, float c, float s); /* CBLAS */

/* ROT wrappers - SROTG */
FBR_EXPORT void cblas_srotg(float *a, float *b, float *c, float *s); /* CBLAS */

/* ROT wrappers - SROTM */
FBR_EXPORT void cblas_srotm(int n, float *x, int incx, float *y, int incy, const float *param); /* CBLAS */

/* ROT wrappers - SROTMG */
FBR_EXPORT void cblas_srotmg(float *d1, float *d2, float *x1, float y1, float *param); /* CBLAS */

/* Extension operations */

/* ====================================================================
   BLAS Level 1 - Double Precision (D prefix)
   ==================================================================== */

/* AXPY operations */

/* COPY operations */

/* DOT product operations */
FBR_EXPORT double cblas_ddot(int n, const double *x, int incx, const double *y, int incy); /* CBLAS */
FBR_EXPORT double cblas_dsdot(int n, double b, const double *x, int incx, const double *y, int incy); /* CBLAS */

/* ASUM operations */
FBR_EXPORT double cblas_dasum(int n, const double *x, int incx); /* CBLAS */

/* NRM2 operations */
FBR_EXPORT double cblas_dnrm2(int n, const double *x, int incx); /* CBLAS */

/* AMAX operations */
FBR_EXPORT int cblas_idamax(int n, const double *x, int incx); /* CBLAS - 0-based index */

/* SCAL operations */

/* SWAP operations */
FBR_EXPORT void cblas_daxpy(int n, double alpha, const double *x, int incx, double *y, int incy); /* CBLAS */
FBR_EXPORT void cblas_dcopy(int n, const double *x, int incx, double *y, int incy); /* CBLAS */
FBR_EXPORT void cblas_dscal(int n, double alpha, double *x, int incx); /* CBLAS */
FBR_EXPORT void cblas_dswap(int n, double *x, int incx, double *y, int incy); /* CBLAS */

/* ROT operations */

/* ROT wrappers - DROT */
FBR_EXPORT void cblas_drot(int n, double *x, int incx, double *y, int incy,
                double c, double s); /* CBLAS */

/* ROT wrappers - DROTG */
FBR_EXPORT void cblas_drotg(double *a, double *b, double *c, double *s); /* CBLAS */

/* ROT wrappers - DROTM */
FBR_EXPORT void cblas_drotm(int n, double *x, int incx, double *y, int incy, const double *param); /* CBLAS */

/* ROT wrappers - DROTMG */
FBR_EXPORT void cblas_drotmg(double *d1, double *d2, double *x1, double y1, double *param); /* CBLAS */

/* Extension operations */

/* ====================================================================
   BLAS Level 1 - Complex Single Precision (C prefix)
   ==================================================================== */

/* AXPY operations */

/* COPY operations */

/* DOT product operations */
FBR_EXPORT void cblas_cdotu(float_complex *result, int n, const float_complex *x, int incx,
                            const float_complex *y, int incy); /* CBLAS hidden-pointer convention */
FBR_EXPORT void cblas_cdotc(float_complex *result, int n, const float_complex *x, int incx,
                            const float_complex *y, int incy); /* CBLAS hidden-pointer convention */

/* ASUM operations */
FBR_EXPORT float cblas_scasum(int n, const float_complex *x, int incx); /* CBLAS */

/* NRM2 operations */
FBR_EXPORT float cblas_scnrm2(int n, const float_complex *x, int incx); /* CBLAS */

/* AMAX operations */
FBR_EXPORT int cblas_icamax(int n, const float_complex *x, int incx); /* CBLAS - 0-based index */

/* NRM2 wrappers - complex variants */
FBR_EXPORT float cblas_cnrm2(int n, const float_complex *x, int incx); /* CBLAS */

/* SCAL operations */
FBR_EXPORT void cblas_csscal(int n, float alpha, float_complex *x, int incx); /* CBLAS */

/* SWAP operations */
FBR_EXPORT void cblas_caxpy(int n, const float_complex *alpha, const float_complex *x, int incx, float_complex *y, int incy); /* CBLAS */
FBR_EXPORT void cblas_ccopy(int n, const float_complex *x, int incx, float_complex *y, int incy); /* CBLAS */
FBR_EXPORT void cblas_cscal(int n, const float_complex *alpha, float_complex *x, int incx); /* CBLAS */
FBR_EXPORT void cblas_cswap(int n, float_complex *x, int incx, float_complex *y, int incy); /* CBLAS */

/* ROT operations */
FBR_EXPORT void cblas_crot(int n, float_complex *x, int incx, float_complex *y, int incy, float c, float_complex s); /* CBLAS */
FBR_EXPORT void cblas_crotg(float_complex *a, float_complex *b, float *c, float_complex *s); /* CBLAS */
FBR_EXPORT void cblas_csrot(int n, float_complex *x, int incx, float_complex *y, int incy, float c, float s); /* CBLAS */

/* Extension operations */

/* ====================================================================
   BLAS Level 1 - Complex Double Precision (Z prefix)
   ==================================================================== */

/* AXPY operations */

/* COPY operations */

/* DOT product operations */
FBR_EXPORT void cblas_zdotu(double_complex *result, int n, const double_complex *x, int incx,
                            const double_complex *y, int incy); /* CBLAS hidden-pointer convention */
FBR_EXPORT void cblas_zdotc(double_complex *result, int n, const double_complex *x, int incx,
                            const double_complex *y, int incy); /* CBLAS hidden-pointer convention */

/* ASUM operations */
FBR_EXPORT double cblas_dzasum(int n, const double_complex *x, int incx); /* CBLAS */

/* NRM2 operations */
FBR_EXPORT double cblas_dznrm2(int n, const double_complex *x, int incx); /* CBLAS */

/* AMAX operations */
FBR_EXPORT int cblas_izamax(int n, const double_complex *x, int incx); /* CBLAS - 0-based index */

/* NRM2 wrappers - complex double variants */

/* SCAL operations */
FBR_EXPORT void cblas_zdscal(int n, double alpha, double_complex *x, int incx); /* CBLAS */

/* SWAP operations */
FBR_EXPORT void cblas_zaxpy(int n, const double_complex *alpha, const double_complex *x, int incx, double_complex *y, int incy); /* CBLAS */
FBR_EXPORT void cblas_zcopy(int n, const double_complex *x, int incx, double_complex *y, int incy); /* CBLAS */
FBR_EXPORT void cblas_zscal(int n, const double_complex *alpha, double_complex *x, int incx); /* CBLAS */
FBR_EXPORT void cblas_zswap(int n, double_complex *x, int incx, double_complex *y, int incy); /* CBLAS */

/* ROT operations */

FBR_EXPORT void cblas_zrot(int n, double_complex *x, int incx, double_complex *y, int incy, double c, double_complex s); /* CBLAS */
FBR_EXPORT void cblas_zrotg(double_complex *a, double_complex *b, double *c, double_complex *s); /* CBLAS */
FBR_EXPORT void cblas_zdrot(int n, double_complex *x, int incx, double_complex *y, int incy, double c, double s); /* CBLAS */

/* Extension operations */

/* ====================================================================
   Wrapper function declarations for extension operations
   ==================================================================== */

/* Reduction Operations - Sum */
FBR_EXPORT float cblas_ssum(int n, const float *x, int incx);
FBR_EXPORT double cblas_dsum(int n, const double *x, int incx);
float _Complex cblas_csum(int n, const float _Complex *x, int incx);
double _Complex cblas_zsum(int n, const double _Complex *x, int incx);

/* Reduction Operations - Max */
FBR_EXPORT float cblas_smax(int n, const float *x, int incx);
FBR_EXPORT double cblas_dmax(int n, const double *x, int incx);
FBR_EXPORT float cblas_cmax(int n, const float _Complex *x, int incx);
FBR_EXPORT double cblas_zmax(int n, const double _Complex *x, int incx);

/* Reduction Operations - Min */
FBR_EXPORT float cblas_smin(int n, const float *x, int incx);
FBR_EXPORT double cblas_dmin(int n, const double *x, int incx);
FBR_EXPORT float cblas_cmin(int n, const float _Complex *x, int incx);
FBR_EXPORT double cblas_zmin(int n, const double _Complex *x, int incx);

/* Reduction Operations - Product */
FBR_EXPORT float cblas_sprod(int n, const float *x, int incx);
FBR_EXPORT double cblas_dprod(int n, const double *x, int incx);
float _Complex cblas_cprod(int n, const float _Complex *x, int incx);
double _Complex cblas_zprod(int n, const double _Complex *x, int incx);

/* Batch Operations */
FBR_EXPORT void cblas_sbatch(int n, float alpha, const float *x, int incx, float *y, int incy, int batch_count);
FBR_EXPORT void cblas_dbatch(int n, double alpha, const double *x, int incx, double *y, int incy, int batch_count);
FBR_EXPORT void cblas_cbatch(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex *y, int incy, int batch_count);
FBR_EXPORT void cblas_zbatch(int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex *y, int incy, int batch_count);

/* Mask Operations */
FBR_EXPORT void cblas_smask(int n, const float *x, int incx, const int *mask, float *y, int incy);
FBR_EXPORT void cblas_dmask(int n, const double *x, int incx, const int *mask, double *y, int incy);
FBR_EXPORT void cblas_cmask(int n, const float _Complex *x, int incx, const int *mask, float _Complex *y, int incy);
FBR_EXPORT void cblas_zmask(int n, const double _Complex *x, int incx, const int *mask, double _Complex *y, int incy);

/* Range Operations */
FBR_EXPORT void cblas_srange(int n, float start, float step, float *x);
FBR_EXPORT void cblas_drange(int n, double start, double step, double *x);
FBR_EXPORT void cblas_crange(int n, float _Complex start, float _Complex step, float _Complex *x);
FBR_EXPORT void cblas_zrange(int n, double _Complex start, double _Complex step, double _Complex *x);

/* Range Statistics Operations */
FBR_EXPORT void cblas_sranges(int n, const float *x, int incx, float *minval, float *maxval, float *range);
FBR_EXPORT void cblas_dranges(int n, const double *x, int incx, double *minval, double *maxval, double *range);
FBR_EXPORT void cblas_cranges(int n, const float _Complex *x, int incx, float *minval, float *maxval, float *range);
FBR_EXPORT void cblas_zranges(int n, const double _Complex *x, int incx, double *minval, double *maxval, double *range);

/* Stride Operations */
FBR_EXPORT void cblas_sstride(int n, float alpha, const float *x, int incx, float *y, int incy, int stride);
FBR_EXPORT void cblas_dstride(int n, double alpha, const double *x, int incx, double *y, int incy, int stride);
FBR_EXPORT void cblas_cstride(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex *y, int incy, int stride);
FBR_EXPORT void cblas_zstride(int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex *y, int incy, int stride);

/* Vector Operation Function Pointer */
void svec_op_(const int *n_ptr, const float *x, const int *incx_ptr, const float *y, const int *incy_ptr, float *z, const int *incz_ptr, float (*op)(float, float));
FBR_EXPORT void cblas_svec_op(int n, const float *x, int incx, const float *y, int incy, float *z, int incz, float (*op)(float, float));
void dvec_op_(const int *n_ptr, const double *x, const int *incx_ptr, const double *y, const int *incy_ptr, double *z, const int *incz_ptr, double (*op)(double, double));
FBR_EXPORT void cblas_dvec_op(int n, const double *x, int incx, const double *y, int incy, double *z, int incz, double (*op)(double, double));
void cvec_op_(const int *n_ptr, const float _Complex *x, const int *incx_ptr, const float _Complex *y, const int *incy_ptr, float _Complex *z, const int *incz_ptr, float _Complex (*op)(float _Complex, float _Complex));
FBR_EXPORT void cblas_cvec_op(int n, const float _Complex *x, int incx, const float _Complex *y, int incy, float _Complex *z, int incz, float _Complex (*op)(float _Complex, float _Complex));
void zvec_op_(const int *n_ptr, const double _Complex *x, const int *incx_ptr, const double _Complex *y, const int *incy_ptr, double _Complex *z, const int *incz_ptr, double _Complex (*op)(double _Complex, double _Complex));
FBR_EXPORT void cblas_zvec_op(int n, const double _Complex *x, int incx, const double _Complex *y, int incy, double _Complex *z, int incz, double _Complex (*op)(double _Complex, double _Complex));

/* ====================================================================
   BLAS Level 1 - Internal helpers (not DLL-exported; used within library)
   These functions have different calling conventions than cblas_* variants
   (e.g. scalar alpha by value, or 1-based index returns) and are used
   by batch/stride extensions in the same library.
   ==================================================================== */

BLAS_L1_KERNEL void caxpy_ref(int n, float_complex alpha, const float_complex *x, int incx, float_complex *y, int incy);
BLAS_L1_KERNEL void zaxpy_ref(int n, double_complex alpha, const double_complex *x, int incx, double_complex *y, int incy);
BLAS_L1_KERNEL void cscal_ref(int n, float_complex alpha, float_complex *x, int incx);
BLAS_L1_KERNEL void zscal_ref(int n, double_complex alpha, double_complex *x, int incx);
BLAS_L1_KERNEL float_complex cdotc_ref(int n, const float_complex *x, int incx, const float_complex *y, int incy);
BLAS_L1_KERNEL float_complex cdotu_ref(int n, const float_complex *x, int incx, const float_complex *y, int incy);
BLAS_L1_KERNEL double_complex zdotc_ref(int n, const double_complex *x, int incx, const double_complex *y, int incy);
BLAS_L1_KERNEL double_complex zdotu_ref(int n, const double_complex *x, int incx, const double_complex *y, int incy);
BLAS_L1_KERNEL int isamax_ref(int n, const float *x, int incx);
BLAS_L1_KERNEL int idamax_ref(int n, const double *x, int incx);
BLAS_L1_KERNEL int icamax_ref(int n, const float_complex *x, int incx);
BLAS_L1_KERNEL int izamax_ref(int n, const double_complex *x, int incx);

/* AXPBY (alpha*x + beta*y → y) */
FBR_EXPORT void cblas_saxpby(int n, float alpha, const float *x, int incx, float beta, float *y, int incy);
FBR_EXPORT void cblas_daxpby(int n, double alpha, const double *x, int incx, double beta, double *y, int incy);
FBR_EXPORT void cblas_caxpby(int n, const float _Complex *alpha, const float _Complex *x, int incx,
                             const float _Complex *beta, float _Complex *y, int incy);
FBR_EXPORT void cblas_zaxpby(int n, const double _Complex *alpha, const double _Complex *x, int incx,
                             const double _Complex *beta, double _Complex *y, int incy);

/* Batched AXPY (uniform-n, single alpha) */
FBR_EXPORT void cblas_saxpy_batch(int n, float alpha, const float *x, int incx, float *y, int incy, int batch_count);
FBR_EXPORT void cblas_daxpy_batch(int n, double alpha, const double *x, int incx, double *y, int incy, int batch_count);
FBR_EXPORT void cblas_caxpy_batch(int n, const float _Complex *alpha, const float _Complex *x, int incx,
                                  float _Complex *y, int incy, int batch_count);
FBR_EXPORT void cblas_zaxpy_batch(int n, const double _Complex *alpha, const double _Complex *x, int incx,
                                  double _Complex *y, int incy, int batch_count);
FBR_EXPORT void cblas_saxpy_batch_strided(int n, float alpha, const float *x, int incx, long long stride_x, float *y,
                                          int incy, long long stride_y, int batch_count);
FBR_EXPORT void cblas_daxpy_batch_strided(int n, double alpha, const double *x, int incx, long long stride_x, double *y,
                                          int incy, long long stride_y, int batch_count);
FBR_EXPORT void cblas_caxpy_batch_strided(int n, const float _Complex *alpha, const float _Complex *x, int incx,
                                          long long stride_x, float _Complex *y, int incy, long long stride_y,
                                          int batch_count);
FBR_EXPORT void cblas_zaxpy_batch_strided(int n, const double _Complex *alpha, const double _Complex *x, int incx,
                                          long long stride_x, double _Complex *y, int incy, long long stride_y,
                                          int batch_count);

/* Batched COPY (uniform-n) */
FBR_EXPORT void cblas_scopy_batch(int n, const float *x, int incx, float *y, int incy, int batch_count);
FBR_EXPORT void cblas_dcopy_batch(int n, const double *x, int incx, double *y, int incy, int batch_count);
FBR_EXPORT void cblas_ccopy_batch(int n, const float _Complex *x, int incx, float _Complex *y, int incy,
                                  int batch_count);
FBR_EXPORT void cblas_zcopy_batch(int n, const double _Complex *x, int incx, double _Complex *y, int incy,
                                  int batch_count);
FBR_EXPORT void cblas_scopy_batch_strided(int n, const float *x, int incx, long long stride_x, float *y, int incy,
                                          long long stride_y, int batch_count);
FBR_EXPORT void cblas_dcopy_batch_strided(int n, const double *x, int incx, long long stride_x, double *y, int incy,
                                          long long stride_y, int batch_count);
FBR_EXPORT void cblas_ccopy_batch_strided(int n, const float _Complex *x, int incx, long long stride_x,
                                          float _Complex *y, int incy, long long stride_y, int batch_count);
FBR_EXPORT void cblas_zcopy_batch_strided(int n, const double _Complex *x, int incx, long long stride_x,
                                          double _Complex *y, int incy, long long stride_y, int batch_count);

#ifdef __cplusplus
}
#endif

#endif /* BLAS_L1_REFERENCE_H */

