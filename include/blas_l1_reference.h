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
BLAS_L1_KERNEL void saxpy_ref(int n, float alpha, const float *x, int incx, float *y, int incy);
BLAS_L1_KERNEL void sbatch_ref(int n, float alpha, const float *x, int incx, float *y, int incy, int batch_count);
BLAS_L1_KERNEL void sstride_ref(int n, float alpha, const float *x, int incx, float *y, int incy, int stride);

/* COPY operations */
BLAS_L1_KERNEL void scopy_ref(int n, const float *x, int incx, float *y, int incy);

/* DOT product operations */
BLAS_L1_KERNEL float sdot_ref(int n, const float *x, int incx, const float *y, int incy);
BLAS_L1_KERNEL float sdsdot_ref(int n, float b, const float *x, int incx, const float *y, int incy);
float sdsdot_(const int *n_ptr, const float *b_ptr, const float *x, const int *incx_ptr, const float *y, const int *incy_ptr); /* Fortran */
float cblas_sdsdot(int n, float b, const float *x, int incx, const float *y, int incy); /* CBLAS */

/* ASUM operations */
BLAS_L1_KERNEL float sasum_ref(int n, const float *x, int incx);

/* NRM2 operations */
BLAS_L1_KERNEL float snrm2_ref(int n, const float *x, int incx);

/* SCAL operations */
BLAS_L1_KERNEL void sscal_ref(int n, float alpha, float *x, int incx);

/* SWAP operations */
BLAS_L1_KERNEL void sswap_ref(int n, float *x, int incx, float *y, int incy);

/* ROT operations */
BLAS_L1_KERNEL void srot_ref(int n, float *x, int incx, float *y, int incy, float c, float s);
BLAS_L1_KERNEL void srotg_ref(float *a, float *b, float *c, float *s);
BLAS_L1_KERNEL void srotm_ref(int n, float *x, int incx, float *y, int incy, const float *param);
BLAS_L1_KERNEL void srotmg_ref(float *d1, float *d2, float *b1, float b2, float *param);

/* ROT wrappers - SROT */
void srot_(const int *n_ptr, float *x, const int *incx_ptr, float *y, const int *incy_ptr,
           const float *c_ptr, const float *s_ptr); /* Fortran */
void cblas_srot(int n, float *x, int incx, float *y, int incy, float c, float s); /* CBLAS */

/* ROT wrappers - SROTG */
void srotg_(float *a, float *b, float *c, float *s); /* Fortran */

/* ROT wrappers - SROTM */
void srotm_(const int *n_ptr, float *x, const int *incx_ptr, float *y, const int *incy_ptr,
           const float *param); /* Fortran */
void cblas_srotm(int n, float *x, int incx, float *y, int incy, const float *param); /* CBLAS */

/* ROT wrappers - SROTMG */
void srotmg_(float *d1, float *d2, float *x1, const float *y1_ptr, float *param); /* Fortran */
void cblas_srotmg(float *d1, float *d2, float *x1, float y1, float *param); /* CBLAS */

/* Extension operations */
BLAS_L1_KERNEL void smask_ref(int n, const float *x, int incx, const int *mask, float *y, int incy);
BLAS_L1_KERNEL float smax_ref(int n, const float *x, int incx);
BLAS_L1_KERNEL float smin_ref(int n, const float *x, int incx);
BLAS_L1_KERNEL float sprod_ref(int n, const float *x, int incx);
BLAS_L1_KERNEL float ssum_ref(int n, const float *x, int incx);
BLAS_L1_KERNEL void srange_ref(int n, float start, float step, float *x);
BLAS_L1_KERNEL void svec_op_ref(int n, const float *x, int incx, const float *y, int incy, float *z, int incz,
                                float (*op)(float, float));

/* ====================================================================
   BLAS Level 1 - Double Precision (D prefix)
   ==================================================================== */

/* AXPY operations */
BLAS_L1_KERNEL void daxpy_ref(int n, double alpha, const double *x, int incx, double *y, int incy);
BLAS_L1_KERNEL void dbatch_ref(int n, double alpha, const double *x, int incx, double *y, int incy, int batch_count);
BLAS_L1_KERNEL void dstride_ref(int n, double alpha, const double *x, int incx, double *y, int incy, int stride);

/* COPY operations */
BLAS_L1_KERNEL void dcopy_ref(int n, const double *x, int incx, double *y, int incy);

/* DOT product operations */
BLAS_L1_KERNEL double ddot_ref(int n, const double *x, int incx, const double *y, int incy);
BLAS_L1_KERNEL double dsdot_ref(int n, double b, const double *x, int incx, const double *y, int incy);
double dsdot_(const int *n_ptr, const double *b_ptr, const double *x, const int *incx_ptr, const double *y, const int *incy_ptr); /* Fortran */
double cblas_dsdot(int n, double b, const double *x, int incx, const double *y, int incy); /* CBLAS */

/* ASUM operations */
BLAS_L1_KERNEL double dasum_ref(int n, const double *x, int incx);

/* NRM2 operations */
BLAS_L1_KERNEL double dnrm2_ref(int n, const double *x, int incx);

/* SCAL operations */
BLAS_L1_KERNEL void dscal_ref(int n, double alpha, double *x, int incx);

/* SWAP operations */
BLAS_L1_KERNEL void dswap_ref(int n, double *x, int incx, double *y, int incy);

/* ROT operations */
BLAS_L1_KERNEL void drot_ref(int n, double *x, int incx, double *y, int incy, double c, double s);
BLAS_L1_KERNEL void drotg_ref(double *a, double *b, double *c, double *s);
BLAS_L1_KERNEL void drotm_ref(int n, double *x, int incx, double *y, int incy, const double *param);
BLAS_L1_KERNEL void drotmg_ref(double *d1, double *d2, double *b1, double b2, double *param);

/* ROT wrappers - DROT */
void drot_(const int *n_ptr, double *x, const int *incx_ptr, double *y, const int *incy_ptr,
           const double *c_ptr, const double *s_ptr); /* Fortran */
void cblas_drot(int n, double *x, int incx, double *y, int incy,
                double c, double s); /* CBLAS */

/* ROT wrappers - DROTG */
void drotg_(double *a, double *b, double *c, double *s); /* Fortran */

/* ROT wrappers - DROTM */
void drotm_(const int *n_ptr, double *x, const int *incx_ptr, double *y, const int *incy_ptr,
           const double *param); /* Fortran */
void cblas_drotm(int n, double *x, int incx, double *y, int incy, const double *param); /* CBLAS */

/* ROT wrappers - DROTMG */
void drotmg_(double *d1, double *d2, double *x1, const double *y1_ptr, double *param); /* Fortran */
void cblas_drotmg(double *d1, double *d2, double *x1, double y1, double *param); /* CBLAS */

/* Extension operations */
BLAS_L1_KERNEL void dmask_ref(int n, const double *x, int incx, const int *mask, double *y, int incy);
BLAS_L1_KERNEL double dmax_ref(int n, const double *x, int incx);
BLAS_L1_KERNEL double dmin_ref(int n, const double *x, int incx);
BLAS_L1_KERNEL double dprod_ref(int n, const double *x, int incx);
BLAS_L1_KERNEL double dsum_ref(int n, const double *x, int incx);
BLAS_L1_KERNEL void drange_ref(int n, double start, double step, double *x);
BLAS_L1_KERNEL void dvec_op_ref(int n, const double *x, int incx, const double *y, int incy, double *z, int incz,
                                double (*op)(double, double));

/* ====================================================================
   BLAS Level 1 - Complex Single Precision (C prefix)
   ==================================================================== */

/* AXPY operations */
BLAS_L1_KERNEL void caxpy_ref(int n, float_complex alpha, const float_complex *x, int incx, float_complex *y, int incy);
BLAS_L1_KERNEL void cbatch_ref(int n, float_complex alpha, const float_complex *x, int incx, float_complex *y, int incy,
                               int batch_count);
BLAS_L1_KERNEL void cstride_ref(int n, float_complex alpha, const float_complex *x, int incx, float_complex *y,
                                int incy, int stride);

/* COPY operations */
BLAS_L1_KERNEL void ccopy_ref(int n, const float_complex *x, int incx, float_complex *y, int incy);

/* DOT product operations */
BLAS_L1_KERNEL float_complex cdotu_ref(int n, const float_complex *x, int incx, const float_complex *y, int incy);
BLAS_L1_KERNEL float_complex cdotc_ref(int n, const float_complex *x, int incx, const float_complex *y, int incy);
float_complex cdotu_(const int *n_ptr, const float_complex *x, const int *incx_ptr, const float_complex *y, const int *incy_ptr); /* Fortran */
float_complex cdotc_(const int *n_ptr, const float_complex *x, const int *incx_ptr, const float_complex *y, const int *incy_ptr); /* Fortran */

/* ASUM operations */
BLAS_L1_KERNEL float scasum_ref(int n, const float_complex *x, int incx);

/* NRM2 operations */
BLAS_L1_KERNEL float scnrm2_ref(int n, const float_complex *x, int incx);

/* NRM2 wrappers - complex variants */
float cnrm2_(const int *n_ptr, const float_complex *x, const int *incx_ptr); /* Fortran */
float cblas_cnrm2(int n, const float_complex *x, int incx); /* CBLAS */
float scnrm2_(const int *n_ptr, const float_complex *x, const int *incx_ptr); /* Fortran */

/* SCAL operations */
BLAS_L1_KERNEL void cscal_ref(int n, float_complex alpha, float_complex *x, int incx);
BLAS_L1_KERNEL void csscal_ref(int n, float alpha, float_complex *x, int incx);
void csscal_(const int *n_ptr, const float *alpha_ptr, float_complex *x, const int *incx_ptr); /* Fortran */
void cblas_csscal(int n, float alpha, float_complex *x, int incx); /* CBLAS */

/* SWAP operations */
BLAS_L1_KERNEL void cswap_ref(int n, float_complex *x, int incx, float_complex *y, int incy);

/* ROT operations */
BLAS_L1_KERNEL void crot_ref(int n, float_complex *x, int incx, float_complex *y, int incy, float c, float_complex s);
void crot_(const int *n_ptr, float_complex *x, const int *incx_ptr, float_complex *y, const int *incy_ptr, const float *c_ptr, const float_complex *s_ptr); /* Fortran */
void cblas_crot(int n, float_complex *x, int incx, float_complex *y, int incy, float c, float_complex s); /* CBLAS */
BLAS_L1_KERNEL void crotg_ref(float_complex *a, float_complex *b, float *c, float_complex *s);
void crotg_(float_complex *a, float_complex *b, float *c, float_complex *s); /* Fortran */
void cblas_crotg(float_complex *a, float_complex *b, float *c, float_complex *s); /* CBLAS */
BLAS_L1_KERNEL void csrot_ref(int n, float_complex *x, int incx, float_complex *y, int incy, float c, float s);
void csrot_(const int *n_ptr, float_complex *x, const int *incx_ptr, float_complex *y, const int *incy_ptr, const float *c_ptr, const float *s_ptr); /* Fortran */
void cblas_csrot(int n, float_complex *x, int incx, float_complex *y, int incy, float c, float s); /* CBLAS */

/* Extension operations */
BLAS_L1_KERNEL void cmask_ref(int n, const float_complex *x, int incx, const int *mask, float_complex *y, int incy);
BLAS_L1_KERNEL float cmax_ref(int n, const float_complex *x, int incx);
BLAS_L1_KERNEL float cmin_ref(int n, const float_complex *x, int incx);
BLAS_L1_KERNEL float_complex cprod_ref(int n, const float_complex *x, int incx);
BLAS_L1_KERNEL float_complex csum_ref(int n, const float_complex *x, int incx);
BLAS_L1_KERNEL void crange_ref(int n, float_complex start, float_complex step, float_complex *x);
BLAS_L1_KERNEL void cvec_op_ref(int n, const float_complex *x, int incx, const float_complex *y, int incy,
                                float_complex *z, int incz, float_complex (*op)(float_complex, float_complex));

/* ====================================================================
   BLAS Level 1 - Complex Double Precision (Z prefix)
   ==================================================================== */

/* AXPY operations */
BLAS_L1_KERNEL void zaxpy_ref(int n, double_complex alpha, const double_complex *x, int incx, double_complex *y,
                              int incy);
BLAS_L1_KERNEL void zbatch_ref(int n, double_complex alpha, const double_complex *x, int incx, double_complex *y,
                               int incy, int batch_count);
BLAS_L1_KERNEL void zstride_ref(int n, double_complex alpha, const double_complex *x, int incx, double_complex *y,
                                int incy, int stride);

/* COPY operations */
BLAS_L1_KERNEL void zcopy_ref(int n, const double_complex *x, int incx, double_complex *y, int incy);

/* DOT product operations */
BLAS_L1_KERNEL double_complex zdotu_ref(int n, const double_complex *x, int incx, const double_complex *y, int incy);
BLAS_L1_KERNEL double_complex zdotc_ref(int n, const double_complex *x, int incx, const double_complex *y, int incy);
double_complex zdotu_(const int *n_ptr, const double_complex *x, const int *incx_ptr, const double_complex *y, const int *incy_ptr); /* Fortran */
double_complex zdotc_(const int *n_ptr, const double_complex *x, const int *incx_ptr, const double_complex *y, const int *incy_ptr); /* Fortran */

/* ASUM operations */
BLAS_L1_KERNEL double dzasum_ref(int n, const double_complex *x, int incx);

/* NRM2 operations */
BLAS_L1_KERNEL double dznrm2_ref(int n, const double_complex *x, int incx);
double dznrm2_(const int *n_ptr, const double_complex *x, const int *incx_ptr); /* Fortran */
double cblas_dznrm2(int n, const double_complex *x, int incx); /* CBLAS */
BLAS_L1_KERNEL double znrm2_ref(int n, const double_complex *x, int incx);

/* NRM2 wrappers - complex double variants */
double znrm2_(const int *n_ptr, const double_complex *x, const int *incx_ptr); /* Fortran */

/* SCAL operations */
BLAS_L1_KERNEL void zscal_ref(int n, double_complex alpha, double_complex *x, int incx);
BLAS_L1_KERNEL void zdscal_ref(int n, double alpha, double_complex *x, int incx);
void zdscal_(const int *n_ptr, const double *alpha_ptr, double_complex *x, const int *incx_ptr); /* Fortran */
void cblas_zdscal(int n, double alpha, double_complex *x, int incx); /* CBLAS */

/* SWAP operations */
BLAS_L1_KERNEL void zswap_ref(int n, double_complex *x, int incx, double_complex *y, int incy);

/* ROT operations */
BLAS_L1_KERNEL void zrot_ref(int n, double_complex *x, int incx, double_complex *y, int incy, double c,
                             double_complex s);
void zrot_(const int *n_ptr, double_complex *x, const int *incx_ptr, double_complex *y, const int *incy_ptr, const double *c_ptr, const double_complex *s_ptr); /* Fortran */
void cblas_zrot(int n, double_complex *x, int incx, double_complex *y, int incy, double c, double_complex s); /* CBLAS */
BLAS_L1_KERNEL void zrotg_ref(double_complex *a, double_complex *b, double *c, double_complex *s);
void zrotg_(double_complex *a, double_complex *b, double *c, double_complex *s); /* Fortran */
void cblas_zrotg(double_complex *a, double_complex *b, double *c, double_complex *s); /* CBLAS */
BLAS_L1_KERNEL void zdrot_ref(int n, double_complex *x, int incx, double_complex *y, int incy, double c, double s);
void zdrot_(const int *n_ptr, double_complex *x, const int *incx_ptr, double_complex *y, const int *incy_ptr, const double *c_ptr, const double *s_ptr); /* Fortran */
void cblas_zdrot(int n, double_complex *x, int incx, double_complex *y, int incy, double c, double s); /* CBLAS */

/* Extension operations */
BLAS_L1_KERNEL void zmask_ref(int n, const double_complex *x, int incx, const int *mask, double_complex *y, int incy);
BLAS_L1_KERNEL double zmax_ref(int n, const double_complex *x, int incx);
BLAS_L1_KERNEL double zmin_ref(int n, const double_complex *x, int incx);
BLAS_L1_KERNEL double_complex zprod_ref(int n, const double_complex *x, int incx);
BLAS_L1_KERNEL double_complex zsum_ref(int n, const double_complex *x, int incx);
BLAS_L1_KERNEL void zrange_ref(int n, double_complex start, double_complex step, double_complex *x);
BLAS_L1_KERNEL void zvec_op_ref(int n, const double_complex *x, int incx, const double_complex *y, int incy,
                                double_complex *z, int incz, double_complex (*op)(double_complex, double_complex));

/* ====================================================================
   BLAS Level 1 - Index operations (return integer index)
   ==================================================================== */

BLAS_L1_KERNEL int isamax_ref(int n, const float *x, int incx);
BLAS_L1_KERNEL int idamax_ref(int n, const double *x, int incx);
BLAS_L1_KERNEL int icamax_ref(int n, const float_complex *x, int incx);
BLAS_L1_KERNEL int izamax_ref(int n, const double_complex *x, int incx);

#ifdef __cplusplus
}
#endif

#endif /* BLAS_L1_REFERENCE_H */
