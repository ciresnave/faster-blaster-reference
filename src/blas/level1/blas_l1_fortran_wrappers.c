/**
 * @file blas_l1_fortran_wrappers.c
 * @brief Fortran ABI wrappers for BLAS Level 1 operations (consolidated)
 *
 * These thin wrappers translate Fortran calling conventions (all params by pointer,
 * trailing underscore names) to the public CBLAS API (cblas_*), which in turn
 * calls the _ref implementation.  Never call _ref directly here — always go
 * through cblas_* so that any future instrumentation or validation in the CBLAS
 * layer is exercised.
 *
 * Covered precisions: S (float), D (double), C (complex float), Z (complex double)
 *
 * NOTE: faster-blaster uses these symbols via its auto-convention vtable loading
 * (fb_enumerate_and_populate). The CBLAS wrappers in each *.c file are the
 * preferred public API; these Fortran wrappers exist for ABI compatibility with
 * Fortran-calling code and tests that directly link against them.
 */
#include <blas_reference.h>

/* ====================================================================
   Single precision (S)
   ==================================================================== */

void saxpy_(const int *n_ptr, const float *alpha_ptr, const float *x,
            const int *incx_ptr, float *y, const int *incy_ptr) {
    cblas_saxpy(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr);
}

void sbatch_(const int *n_ptr, const float *alpha_ptr, const float *x,
             const int *incx_ptr, float *y, const int *incy_ptr,
             const int *batch_count_ptr) {
    cblas_sbatch(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr, *batch_count_ptr);
}

void scopy_(const int *n_ptr, const float *x, const int *incx_ptr,
            float *y, const int *incy_ptr) {
    cblas_scopy(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

void smask_(const int *n_ptr, const float *x, const int *incx_ptr,
            const int *mask, float *y, const int *incy_ptr) {
    cblas_smask(*n_ptr, x, *incx_ptr, mask, y, *incy_ptr);
}

void srange_(const int *n_ptr, const float *start_ptr, const float *step_ptr,
             float *x) {
    cblas_srange(*n_ptr, *start_ptr, *step_ptr, x);
}

void sranges_(const int *n_ptr, const float *x, const int *incx_ptr,
              float *minval, float *maxval, float *range) {
    cblas_sranges(*n_ptr, x, *incx_ptr, minval, maxval, range);
}

void srot_(const int *n_ptr, float *x, const int *incx_ptr,
           float *y, const int *incy_ptr,
           const float *c_ptr, const float *s_ptr) {
    cblas_srot(*n_ptr, x, *incx_ptr, y, *incy_ptr, *c_ptr, *s_ptr);
}

void srotg_(float *a, float *b, float *c, float *s) {
    cblas_srotg(a, b, c, s);
}

void srotm_(const int *n_ptr, float *x, const int *incx_ptr,
            float *y, const int *incy_ptr, const float *param) {
    cblas_srotm(*n_ptr, x, *incx_ptr, y, *incy_ptr, param);
}

void srotmg_(float *d1, float *d2, float *x1, const float *y1_ptr,
             float *param) {
    cblas_srotmg(d1, d2, x1, *y1_ptr, param);
}

void sscal_(const int *n_ptr, const float *alpha_ptr, float *x,
            const int *incx_ptr) {
    cblas_sscal(*n_ptr, *alpha_ptr, x, *incx_ptr);
}

void sstride_(const int *n_ptr, const float *alpha_ptr, const float *x,
              const int *incx_ptr, float *y, const int *incy_ptr,
              const int *stride_ptr) {
    cblas_sstride(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr, *stride_ptr);
}

void sswap_(const int *n_ptr, float *x, const int *incx_ptr,
            float *y, const int *incy_ptr) {
    cblas_sswap(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

void svec_op_(const int *n_ptr, const float *x, const int *incx_ptr,
              const float *y, const int *incy_ptr, float *z,
              const int *incz_ptr, float (*op)(float, float)) {
    cblas_svec_op(*n_ptr, x, *incx_ptr, y, *incy_ptr, z, *incz_ptr, op);
}

/* ====================================================================
   Double precision (D)
   ==================================================================== */

void daxpy_(const int *n_ptr, const double *alpha_ptr, const double *x,
            const int *incx_ptr, double *y, const int *incy_ptr) {
    cblas_daxpy(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr);
}

void dbatch_(const int *n_ptr, const double *alpha_ptr, const double *x,
             const int *incx_ptr, double *y, const int *incy_ptr,
             const int *batch_count_ptr) {
    cblas_dbatch(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr, *batch_count_ptr);
}

void dcopy_(const int *n_ptr, const double *x, const int *incx_ptr,
            double *y, const int *incy_ptr) {
    cblas_dcopy(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

void dmask_(const int *n_ptr, const double *x, const int *incx_ptr,
            const int *mask, double *y, const int *incy_ptr) {
    cblas_dmask(*n_ptr, x, *incx_ptr, mask, y, *incy_ptr);
}

void drange_(const int *n_ptr, const double *start_ptr, const double *step_ptr,
             double *x) {
    cblas_drange(*n_ptr, *start_ptr, *step_ptr, x);
}

void dranges_(const int *n_ptr, const double *x, const int *incx_ptr,
              double *minval, double *maxval, double *range) {
    cblas_dranges(*n_ptr, x, *incx_ptr, minval, maxval, range);
}

void drot_(const int *n_ptr, double *x, const int *incx_ptr,
           double *y, const int *incy_ptr,
           const double *c_ptr, const double *s_ptr) {
    cblas_drot(*n_ptr, x, *incx_ptr, y, *incy_ptr, *c_ptr, *s_ptr);
}

void drotg_(double *a, double *b, double *c, double *s) {
    cblas_drotg(a, b, c, s);
}

void drotm_(const int *n_ptr, double *x, const int *incx_ptr,
            double *y, const int *incy_ptr, const double *param) {
    cblas_drotm(*n_ptr, x, *incx_ptr, y, *incy_ptr, param);
}

void drotmg_(double *d1, double *d2, double *x1, const double *y1_ptr,
             double *param) {
    cblas_drotmg(d1, d2, x1, *y1_ptr, param);
}

void dscal_(const int *n_ptr, const double *alpha_ptr, double *x,
            const int *incx_ptr) {
    cblas_dscal(*n_ptr, *alpha_ptr, x, *incx_ptr);
}

void dstride_(const int *n_ptr, const double *alpha_ptr, const double *x,
              const int *incx_ptr, double *y, const int *incy_ptr,
              const int *stride_ptr) {
    cblas_dstride(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr, *stride_ptr);
}

void dswap_(const int *n_ptr, double *x, const int *incx_ptr,
            double *y, const int *incy_ptr) {
    cblas_dswap(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

void dvec_op_(const int *n_ptr, const double *x, const int *incx_ptr,
              const double *y, const int *incy_ptr, double *z,
              const int *incz_ptr, double (*op)(double, double)) {
    cblas_dvec_op(*n_ptr, x, *incx_ptr, y, *incy_ptr, z, *incz_ptr, op);
}

/* ====================================================================
   Complex single precision (C)
   ==================================================================== */

void caxpy_(const int *n_ptr, const float _Complex *alpha_ptr,
            const float _Complex *x, const int *incx_ptr,
            float _Complex *y, const int *incy_ptr) {
    cblas_caxpy(*n_ptr, alpha_ptr, x, *incx_ptr, y, *incy_ptr);
}

void cbatch_(const int *n_ptr, const float _Complex *alpha_ptr,
             const float _Complex *x, const int *incx_ptr,
             float _Complex *y, const int *incy_ptr,
             const int *batch_count_ptr) {
    cblas_cbatch(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr, *batch_count_ptr);
}

void ccopy_(const int *n_ptr, const float _Complex *x, const int *incx_ptr,
            float _Complex *y, const int *incy_ptr) {
    cblas_ccopy(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

void cmask_(const int *n_ptr, const float _Complex *x, const int *incx_ptr,
            const int *mask, float _Complex *y, const int *incy_ptr) {
    cblas_cmask(*n_ptr, x, *incx_ptr, mask, y, *incy_ptr);
}

void crange_(const int *n_ptr, const float _Complex *start_ptr,
             const float _Complex *step_ptr, float _Complex *x) {
    cblas_crange(*n_ptr, *start_ptr, *step_ptr, x);
}

void cranges_(const int *n_ptr, const float _Complex *x, const int *incx_ptr,
              float *minval, float *maxval, float *range) {
    cblas_cranges(*n_ptr, x, *incx_ptr, minval, maxval, range);
}

void crot_(const int *n_ptr, float_complex *cx, const int *incx_ptr,
           float_complex *cy, const int *incy_ptr,
           const float *c_ptr, const float_complex *s_ptr) {
    cblas_crot(*n_ptr, cx, *incx_ptr, cy, *incy_ptr, *c_ptr, *s_ptr);
}

void crotg_(float_complex *a, float_complex *b, float *c, float_complex *s) {
    cblas_crotg(a, b, c, s);
}

void cscal_(const int *n_ptr, const float _Complex *alpha_ptr,
            float _Complex *x, const int *incx_ptr) {
    cblas_cscal(*n_ptr, alpha_ptr, x, *incx_ptr);
}

void csrot_(const int *n_ptr, float_complex *cx, const int *incx_ptr,
            float_complex *cy, const int *incy_ptr,
            const float *c_ptr, const float *s_ptr) {
    cblas_csrot(*n_ptr, cx, *incx_ptr, cy, *incy_ptr, *c_ptr, *s_ptr);
}

void csscal_(const int *n_ptr, const float *alpha_ptr,
             float_complex *x, const int *incx_ptr) {
    cblas_csscal(*n_ptr, *alpha_ptr, x, *incx_ptr);
}

void cstride_(const int *n_ptr, const float _Complex *alpha_ptr,
              const float _Complex *x, const int *incx_ptr,
              float _Complex *y, const int *incy_ptr,
              const int *stride_ptr) {
    cblas_cstride(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr, *stride_ptr);
}

void cswap_(const int *n_ptr, float _Complex *x, const int *incx_ptr,
            float _Complex *y, const int *incy_ptr) {
    cblas_cswap(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

void cvec_op_(const int *n_ptr, const float _Complex *x, const int *incx_ptr,
              const float _Complex *y, const int *incy_ptr,
              float _Complex *z, const int *incz_ptr,
              float _Complex (*op)(float _Complex, float _Complex)) {
    cblas_cvec_op(*n_ptr, x, *incx_ptr, y, *incy_ptr, z, *incz_ptr, op);
}

/* ====================================================================
   Complex double precision (Z)
   ==================================================================== */

void zaxpy_(const int *n_ptr, const double _Complex *alpha_ptr,
            const double _Complex *x, const int *incx_ptr,
            double _Complex *y, const int *incy_ptr) {
    cblas_zaxpy(*n_ptr, alpha_ptr, x, *incx_ptr, y, *incy_ptr);
}

void zbatch_(const int *n_ptr, const double _Complex *alpha_ptr,
             const double _Complex *x, const int *incx_ptr,
             double _Complex *y, const int *incy_ptr,
             const int *batch_count_ptr) {
    cblas_zbatch(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr, *batch_count_ptr);
}

void zcopy_(const int *n_ptr, const double _Complex *x, const int *incx_ptr,
            double _Complex *y, const int *incy_ptr) {
    cblas_zcopy(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

void zdrot_(const int *n_ptr, double_complex *zx, const int *incx_ptr,
            double_complex *zy, const int *incy_ptr,
            const double *c_ptr, const double *s_ptr) {
    cblas_zdrot(*n_ptr, zx, *incx_ptr, zy, *incy_ptr, *c_ptr, *s_ptr);
}

void zdscal_(const int *n_ptr, const double *alpha_ptr,
             double_complex *x, const int *incx_ptr) {
    cblas_zdscal(*n_ptr, *alpha_ptr, x, *incx_ptr);
}

void zmask_(const int *n_ptr, const double _Complex *x, const int *incx_ptr,
            const int *mask, double _Complex *y, const int *incy_ptr) {
    cblas_zmask(*n_ptr, x, *incx_ptr, mask, y, *incy_ptr);
}

void zrange_(const int *n_ptr, const double _Complex *start_ptr,
             const double _Complex *step_ptr, double _Complex *x) {
    cblas_zrange(*n_ptr, *start_ptr, *step_ptr, x);
}

void zranges_(const int *n_ptr, const double _Complex *x, const int *incx_ptr,
              double *minval, double *maxval, double *range) {
    cblas_zranges(*n_ptr, x, *incx_ptr, minval, maxval, range);
}

void zrot_(const int *n_ptr, double _Complex *zx, const int *incx_ptr,
           double _Complex *zy, const int *incy_ptr,
           const double *c_ptr, const double _Complex *s_ptr) {
    cblas_zrot(*n_ptr, zx, *incx_ptr, zy, *incy_ptr, *c_ptr, *s_ptr);
}

void zrotg_(double_complex *a, double_complex *b, double *c, double_complex *s) {
    cblas_zrotg(a, b, c, s);
}

void zscal_(const int *n_ptr, const double _Complex *alpha_ptr,
            double _Complex *x, const int *incx_ptr) {
    cblas_zscal(*n_ptr, alpha_ptr, x, *incx_ptr);
}

void zstride_(const int *n_ptr, const double _Complex *alpha_ptr,
              const double _Complex *x, const int *incx_ptr,
              double _Complex *y, const int *incy_ptr,
              const int *stride_ptr) {
    cblas_zstride(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr, *stride_ptr);
}

void zswap_(const int *n_ptr, double _Complex *x, const int *incx_ptr,
            double _Complex *y, const int *incy_ptr) {
    cblas_zswap(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

void zvec_op_(const int *n_ptr, const double _Complex *x, const int *incx_ptr,
              const double _Complex *y, const int *incy_ptr,
              double _Complex *z, const int *incz_ptr,
              double _Complex (*op)(double _Complex, double _Complex)) {
    cblas_zvec_op(*n_ptr, x, *incx_ptr, y, *incy_ptr, z, *incz_ptr, op);
}
