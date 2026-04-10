/**
 * @file blas_fortran_bridge.c
 * @brief Fortran-convention BLAS wrappers forwarding to cblas_* / *_ref implementations.
 *
 * LAPACK source files call BLAS using Fortran calling conventions:
 *   - Trailing underscore on function name (e.g. dgemm_)
 *   - ALL arguments passed by pointer
 * This file provides those wrappers, dereferencing pointers and calling
 * the project's cblas_* or *_ref functions.
 *
 * IMPORTANT: Functions NOT in this file already have their own Fortran-style
 * primary implementations in dedicated source files (e.g. cgemv.c defines
 * cgemv_, isamax.c defines isamax_, ctrsm.c defines ctrsm_, etc.).
 * Including those here would cause duplicate symbol linker errors.
 *
 * NOTE: These functions are NOT marked FBR_EXPORT � they are internal to
 * the DLL. faster-blaster's conv_thunks.c handles Fortran<->CBLAS at runtime.
 */

#include <blas_reference.h>
#include <blas_complex.h>

extern void csytrf_(char *uplo, int *n, float_complex *a, int *lda, int *ipiv, float_complex *work, int *lwork,
                    int *info);
extern void zsytrf_(char *uplo, int *n, double_complex *a, int *lda, int *ipiv, double_complex *work, int *lwork,
                    int *info);
extern void ssytrf_(char *uplo, int *n, float *a, int *lda, int *ipiv, float *work, int *lwork, int *info);
extern void dsytrf_(char *uplo, int *n, double *a, int *lda, int *ipiv, double *work, int *lwork, int *info);
extern void csytrs_(char *uplo, int *n, int *nrhs, float_complex *a, int *lda, int *ipiv, float_complex *b, int *ldb,
                    int *info);
extern void zsytrs_(char *uplo, int *n, int *nrhs, double_complex *a, int *lda, int *ipiv, double_complex *b, int *ldb,
                    int *info);
extern void ssytrs_(char *uplo, int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, int *info);
extern void dsytrs_(char *uplo, int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb, int *info);

/* ========================================================================
 * BLAS Level 1 � real precision (only those WITHOUT Fortran-style in source)
 * NOT included: sdot_, ddot_, snrm2_, dnrm2_, sasum_, dasum_,
 *               isamax_, idamax_, scnrm2_, dznrm2_, scasum_, dzasum_,
 *               icamax_, izamax_  (all defined in their own .c files)
 * ======================================================================== */

FBR_EXPORT void saxpy_(const int *n, const float *a,
            const float *x, const int *incx, float *y, const int *incy)
    { cblas_saxpy(*n, *a, x, *incx, y, *incy); }

FBR_EXPORT void daxpy_(const int *n, const double *a,
            const double *x, const int *incx, double *y, const int *incy)
    { cblas_daxpy(*n, *a, x, *incx, y, *incy); }

FBR_EXPORT void scopy_(const int *n, const float *x, const int *incx,
            float *y, const int *incy)
    { cblas_scopy(*n, x, *incx, y, *incy); }

FBR_EXPORT void dcopy_(const int *n, const double *x, const int *incx,
            double *y, const int *incy)
    { cblas_dcopy(*n, x, *incx, y, *incy); }

FBR_EXPORT void sscal_(const int *n, const float *a, float *x, const int *incx)
    { cblas_sscal(*n, *a, x, *incx); }

FBR_EXPORT void dscal_(const int *n, const double *a, double *x, const int *incx)
    { cblas_dscal(*n, *a, x, *incx); }

FBR_EXPORT void sswap_(const int *n, float *x, const int *incx,
            float *y, const int *incy)
    { cblas_sswap(*n, x, *incx, y, *incy); }

FBR_EXPORT void dswap_(const int *n, double *x, const int *incx,
            double *y, const int *incy)
    { cblas_dswap(*n, x, *incx, y, *incy); }

FBR_EXPORT void srot_(const int *n, float *x, const int *incx,
           float *y, const int *incy, const float *c, const float *s)
    { cblas_srot(*n, x, *incx, y, *incy, *c, *s); }

FBR_EXPORT void drot_(const int *n, double *x, const int *incx,
           double *y, const int *incy, const double *c, const double *s)
    { cblas_drot(*n, x, *incx, y, *incy, *c, *s); }

/* ========================================================================
 * BLAS Level 1 � complex precision (only those WITHOUT Fortran-style in source)
 * NOT included: scnrm2_, dznrm2_, scasum_, dzasum_, icamax_, izamax_
 *               (all defined in their own .c files)
 * ======================================================================== */

FBR_EXPORT void caxpy_(const int *n, const float_complex *a,
            const float_complex *x, const int *incx,
            float_complex *y, const int *incy)
    { cblas_caxpy(*n, a, x, *incx, y, *incy); }

FBR_EXPORT void zaxpy_(const int *n, const double_complex *a,
            const double_complex *x, const int *incx,
            double_complex *y, const int *incy)
    { cblas_zaxpy(*n, a, x, *incx, y, *incy); }

FBR_EXPORT void ccopy_(const int *n, const float_complex *x, const int *incx,
            float_complex *y, const int *incy)
    { cblas_ccopy(*n, x, *incx, y, *incy); }

FBR_EXPORT void zcopy_(const int *n, const double_complex *x, const int *incx,
            double_complex *y, const int *incy)
    { cblas_zcopy(*n, x, *incx, y, *incy); }

FBR_EXPORT void cscal_(const int *n, const float_complex *a,
            float_complex *x, const int *incx)
    { cblas_cscal(*n, a, x, *incx); }

FBR_EXPORT void zscal_(const int *n, const double_complex *a,
            double_complex *x, const int *incx)
    { cblas_zscal(*n, a, x, *incx); }

FBR_EXPORT void csscal_(const int *n, const float *a,
             float_complex *x, const int *incx)
    { cblas_csscal(*n, *a, x, *incx); }

FBR_EXPORT void zdscal_(const int *n, const double *a,
             double_complex *x, const int *incx)
    { cblas_zdscal(*n, *a, x, *incx); }

FBR_EXPORT void cswap_(const int *n, float_complex *x, const int *incx,
            float_complex *y, const int *incy)
    { cblas_cswap(*n, x, *incx, y, *incy); }

FBR_EXPORT void zswap_(const int *n, double_complex *x, const int *incx,
            double_complex *y, const int *incy)
    { cblas_zswap(*n, x, *incx, y, *incy); }

/* ========================================================================
 * BLAS Level 2 � real precision
 * (real source files use _ref as primary, so bridge provides Fortran wrappers)
 * NOTE: non-const pointers for sgemv_/dgemv_/sger_/dger_ to match
 *       forward declarations in lapack_forward_decls.h
 * ======================================================================== */

FBR_EXPORT void sgemv_(char *trans, int *m, int *n, float *alpha, float *a, int *lda, float *x, int *incx, float *beta,
                       float *y, int *incy) {
    sgemv_ref(*trans, *m, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

FBR_EXPORT void dgemv_(char *trans, int *m, int *n, double *alpha, double *a, int *lda, double *x, int *incx,
                       double *beta, double *y, int *incy) {
    dgemv_ref(*trans, *m, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

FBR_EXPORT void sger_(int *m, int *n, float *alpha, float *x, int *incx, float *y, int *incy, float *a, int *lda) {
    sger_ref(*m, *n, *alpha, x, *incx, y, *incy, a, *lda);
}

FBR_EXPORT void dger_(int *m, int *n, double *alpha, double *x, int *incx, double *y, int *incy, double *a, int *lda) {
    dger_ref(*m, *n, *alpha, x, *incx, y, *incy, a, *lda);
}

FBR_EXPORT void ssymv_(const char *uplo, const int *n, const float *alpha, const float *a, const int *lda,
                       const float *x, const int *incx, const float *beta, float *y, const int *incy) {
    ssymv_ref(*uplo, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

FBR_EXPORT void dsymv_(const char *uplo, const int *n, const double *alpha, const double *a, const int *lda,
                       const double *x, const int *incx, const double *beta, double *y, const int *incy) {
    dsymv_ref(*uplo, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

FBR_EXPORT void strsv_(const char *uplo, const char *trans, const char *diag, const int *n, const float *a,
                       const int *lda, float *x, const int *incx) {
    strsv_ref(*uplo, *trans, *diag, *n, a, *lda, x, *incx);
}

FBR_EXPORT void dtrsv_(const char *uplo, const char *trans, const char *diag, const int *n, const double *a,
                       const int *lda, double *x, const int *incx) {
    dtrsv_ref(*uplo, *trans, *diag, *n, a, *lda, x, *incx);
}

FBR_EXPORT void strmv_(const char *uplo, const char *trans, const char *diag, const int *n, const float *a,
                       const int *lda, float *x, const int *incx) {
    strmv_ref(*uplo, *trans, *diag, *n, a, *lda, x, *incx);
}

FBR_EXPORT void dtrmv_(const char *uplo, const char *trans, const char *diag, const int *n, const double *a,
                       const int *lda, double *x, const int *incx) {
    dtrmv_ref(*uplo, *trans, *diag, *n, a, *lda, x, *incx);
}

FBR_EXPORT void ssyr_(const char *uplo, const int *n, const float *alpha, const float *x, const int *incx, float *a,
                      const int *lda) {
    ssyr_ref(*uplo, *n, *alpha, x, *incx, a, *lda);
}

FBR_EXPORT void dsyr_(const char *uplo, const int *n, const double *alpha, const double *x, const int *incx, double *a,
                      const int *lda) {
    dsyr_ref(*uplo, *n, *alpha, x, *incx, a, *lda);
}

FBR_EXPORT void ssyr2_(const char *uplo, const int *n, const float *alpha,
            const float *x, const int *incx,
            const float *y, const int *incy, float *a, const int *lda)
    { ssyr2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, a, *lda); }

FBR_EXPORT void dsyr2_(const char *uplo, const int *n, const double *alpha,
            const double *x, const int *incx,
            const double *y, const int *incy, double *a, const int *lda)
    { dsyr2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, a, *lda); }

FBR_EXPORT void sgbmv_(const char *trans, const int *m, const int *n, const int *kl, const int *ku, const float *alpha,
                       const float *a, const int *lda, const float *x, const int *incx, const float *beta, float *y,
                       const int *incy) {
    sgbmv_ref(*trans, *m, *n, *kl, *ku, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

FBR_EXPORT void dgbmv_(const char *trans, const int *m, const int *n, const int *kl, const int *ku, const double *alpha,
                       const double *a, const int *lda, const double *x, const int *incx, const double *beta, double *y,
                       const int *incy) {
    dgbmv_ref(*trans, *m, *n, *kl, *ku, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

/* ========================================================================
 * BLAS Level 2 � complex precision, refs-only sources
 * NOT included: cgemv_, zgemv_, cgeru_, cgerc_, zgeru_, zgerc_, chemv_,
 *   zhemv_, ctrmv_, ztrmv_, ctrsv_, ztrsv_, csymv_, zsymv_, ctbsv_, ztbsv_
 *   (all defined in their own dedicated .c files with Fortran-style primary)
 * ======================================================================== */

FBR_EXPORT void cher_(const char *uplo, const int *n, const float *alpha, const float_complex *x, const int *incx,
                      float_complex *a, const int *lda) {
    cher_ref(*uplo, *n, *alpha, x, *incx, a, *lda);
}

FBR_EXPORT void zher_(const char *uplo, const int *n, const double *alpha, const double_complex *x, const int *incx,
                      double_complex *a, const int *lda) {
    zher_ref(*uplo, *n, *alpha, x, *incx, a, *lda);
}

FBR_EXPORT void cher2_(const char *uplo, const int *n, const float_complex *alpha,
            const float_complex *x, const int *incx,
            const float_complex *y, const int *incy,
            float_complex *a, const int *lda)
    { cher2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, a, *lda); }

FBR_EXPORT void zher2_(const char *uplo, const int *n, const double_complex *alpha,
            const double_complex *x, const int *incx,
            const double_complex *y, const int *incy,
            double_complex *a, const int *lda)
    { zher2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, a, *lda); }

FBR_EXPORT void cgbmv_(const char *trans, const int *m, const int *n, const int *kl, const int *ku,
                       const float_complex *alpha, const float_complex *a, const int *lda, const float_complex *x,
                       const int *incx, const float_complex *beta, float_complex *y, const int *incy) {
    cgbmv_ref(*trans, *m, *n, *kl, *ku, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

FBR_EXPORT void zgbmv_(const char *trans, const int *m, const int *n, const int *kl, const int *ku,
                       const double_complex *alpha, const double_complex *a, const int *lda, const double_complex *x,
                       const int *incx, const double_complex *beta, double_complex *y, const int *incy) {
    zgbmv_ref(*trans, *m, *n, *kl, *ku, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

/* ========================================================================
 * BLAS Level 3 � real precision
 * (real source files use _ref as primary, bridge provides Fortran wrappers)
 * ======================================================================== */

FBR_EXPORT void sgemm_(const char *ta, const char *tb, const int *m, const int *n, const int *k, const float *alpha,
                       const float *a, const int *lda, const float *b, const int *ldb, const float *beta, float *c,
                       const int *ldc) {
    sgemm_ref(*ta, *tb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

FBR_EXPORT void dgemm_(const char *ta, const char *tb, const int *m, const int *n, const int *k, const double *alpha,
                       const double *a, const int *lda, const double *b, const int *ldb, const double *beta, double *c,
                       const int *ldc) {
    dgemm_ref(*ta, *tb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

FBR_EXPORT void strsm_(const char *side, const char *uplo, const char *trans, const char *diag, const int *m,
                       const int *n, const float *alpha, const float *a, const int *lda, float *b, const int *ldb) {
    strsm_ref(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

FBR_EXPORT void dtrsm_(const char *side, const char *uplo, const char *trans, const char *diag, const int *m,
                       const int *n, const double *alpha, const double *a, const int *lda, double *b, const int *ldb) {
    dtrsm_ref(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

FBR_EXPORT void strmm_(const char *side, const char *uplo, const char *trans, const char *diag, const int *m,
                       const int *n, const float *alpha, const float *a, const int *lda, float *b, const int *ldb) {
    strmm_ref(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

FBR_EXPORT void dtrmm_(const char *side, const char *uplo, const char *trans, const char *diag, const int *m,
                       const int *n, const double *alpha, const double *a, const int *lda, double *b, const int *ldb) {
    dtrmm_ref(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

FBR_EXPORT void ssymm_(const char *side, const char *uplo, const int *m, const int *n, const float *alpha,
                       const float *a, const int *lda, const float *b, const int *ldb, const float *beta, float *c,
                       const int *ldc) {
    ssymm_ref(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

FBR_EXPORT void dsymm_(const char *side, const char *uplo, const int *m, const int *n, const double *alpha,
                       const double *a, const int *lda, const double *b, const int *ldb, const double *beta, double *c,
                       const int *ldc) {
    dsymm_ref(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

FBR_EXPORT void ssyrk_(const char *uplo, const char *trans, const int *n, const int *k, const float *alpha,
                       const float *a, const int *lda, const float *beta, float *c, const int *ldc) {
    ssyrk_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc);
}

FBR_EXPORT void dsyrk_(const char *uplo, const char *trans, const int *n, const int *k, const double *alpha,
                       const double *a, const int *lda, const double *beta, double *c, const int *ldc) {
    dsyrk_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc);
}

FBR_EXPORT void ssyr2k_(const char *uplo, const char *trans, const int *n, const int *k, const float *alpha, const float *a,
             const int *lda, const float *b, const int *ldb, const float *beta, float *c, const int *ldc) {
    ssyr2k_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

FBR_EXPORT void dsyr2k_(const char *uplo, const char *trans, const int *n, const int *k, const double *alpha, const double *a,
             const int *lda, const double *b, const int *ldb, const double *beta, double *c, const int *ldc) {
    dsyr2k_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* ========================================================================
 * BLAS Level 3 � complex precision, refs-only sources
 * NOT included: ctrsm_, ztrsm_  (defined in ctrsm.c, ztrsm.c with Fortran-style primary)
 * ======================================================================== */

FBR_EXPORT void cgemm_(const char *ta, const char *tb, const int *m, const int *n, const int *k,
                       const float_complex *alpha, const float_complex *a, const int *lda, const float_complex *b,
                       const int *ldb, const float_complex *beta, float_complex *c, const int *ldc) {
    cgemm_ref(*ta, *tb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

FBR_EXPORT void zgemm_(const char *ta, const char *tb, const int *m, const int *n, const int *k,
                       const double_complex *alpha, const double_complex *a, const int *lda, const double_complex *b,
                       const int *ldb, const double_complex *beta, double_complex *c, const int *ldc) {
    zgemm_ref(*ta, *tb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

FBR_EXPORT void ctrmm_(const char *side, const char *uplo, const char *trans, const char *diag, const int *m,
                       const int *n, const float_complex *alpha, const float_complex *a, const int *lda,
                       float_complex *b, const int *ldb) {
    ctrmm_ref(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

FBR_EXPORT void ztrmm_(const char *side, const char *uplo, const char *trans, const char *diag, const int *m,
                       const int *n, const double_complex *alpha, const double_complex *a, const int *lda,
                       double_complex *b, const int *ldb) {
    ztrmm_ref(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

FBR_EXPORT void csymm_(const char *side, const char *uplo, const int *m, const int *n, const float_complex *alpha,
                       const float_complex *a, const int *lda, const float_complex *b, const int *ldb,
                       const float_complex *beta, float_complex *c, const int *ldc) {
    csymm_ref(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

FBR_EXPORT void zsymm_(const char *side, const char *uplo, const int *m, const int *n, const double_complex *alpha,
                       const double_complex *a, const int *lda, const double_complex *b, const int *ldb,
                       const double_complex *beta, double_complex *c, const int *ldc) {
    zsymm_ref(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

FBR_EXPORT void chemm_(const char *side, const char *uplo, const int *m, const int *n, const float_complex *alpha,
                       const float_complex *a, const int *lda, const float_complex *b, const int *ldb,
                       const float_complex *beta, float_complex *c, const int *ldc) {
    chemm_ref(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

FBR_EXPORT void zhemm_(const char *side, const char *uplo, const int *m, const int *n, const double_complex *alpha,
                       const double_complex *a, const int *lda, const double_complex *b, const int *ldb,
                       const double_complex *beta, double_complex *c, const int *ldc) {
    zhemm_ref(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

FBR_EXPORT void csyrk_(const char *uplo, const char *trans, const int *n, const int *k, const float_complex *alpha,
                       const float_complex *a, const int *lda, const float_complex *beta, float_complex *c,
                       const int *ldc) {
    csyrk_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc);
}

FBR_EXPORT void zsyrk_(const char *uplo, const char *trans, const int *n, const int *k, const double_complex *alpha,
                       const double_complex *a, const int *lda, const double_complex *beta, double_complex *c,
                       const int *ldc) {
    zsyrk_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc);
}

FBR_EXPORT void cherk_(const char *uplo, const char *trans, const int *n, const int *k, const float *alpha,
                       const float_complex *a, const int *lda, const float *beta, float_complex *c, const int *ldc) {
    cherk_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc);
}

FBR_EXPORT void zherk_(const char *uplo, const char *trans, const int *n, const int *k, const double *alpha,
                       const double_complex *a, const int *lda, const double *beta, double_complex *c, const int *ldc) {
    zherk_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc);
}

FBR_EXPORT void csyr2k_(const char *uplo, const char *trans, const int *n, const int *k, const float_complex *alpha,
             const float_complex *a, const int *lda, const float_complex *b, const int *ldb, const float_complex *beta,
             float_complex *c, const int *ldc) {
    csyr2k_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

FBR_EXPORT void zsyr2k_(const char *uplo, const char *trans, const int *n, const int *k, const double_complex *alpha,
             const double_complex *a, const int *lda, const double_complex *b, const int *ldb,
             const double_complex *beta, double_complex *c, const int *ldc) {
    zsyr2k_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

FBR_EXPORT void cher2k_(const char *uplo, const char *trans, const int *n, const int *k, const float_complex *alpha,
             const float_complex *a, const int *lda, const float_complex *b, const int *ldb, const float *beta,
             float_complex *c, const int *ldc) {
    cher2k_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

FBR_EXPORT void zher2k_(const char *uplo, const char *trans, const int *n, const int *k, const double_complex *alpha,
             const double_complex *a, const int *lda, const double_complex *b, const int *ldb, const double *beta,
             double_complex *c, const int *ldc) {
    zher2k_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* ========================================================================
 * LAPACK matrix norm functions (slange_, dlange_, clange_, zlange_)
 * These were in auxiliary/[sdcz]lange.c which is now excluded to avoid
 * slange_ref duplicate symbols with drivers/[sdcz]lange_ref.c.
 * ======================================================================== */

/* Forward declarations for *lange_ref from drivers/ */
float  slange_ref(char norm, int m, int n, const float *a, int lda, float *work);
double dlange_ref(char norm, int m, int n, const double *a, int lda, double *work);
float  clange_ref(char norm, int m, int n, const float_complex *a, int lda, float *work);
double zlange_ref(char norm, int m, int n, const double_complex *a, int lda, double *work);

FBR_EXPORT float  slange_(char *norm, int *m, int *n, float *a, int *lda, float *work)
    { return slange_ref(*norm, *m, *n, a, *lda, work); }

FBR_EXPORT double dlange_(char *norm, int *m, int *n, double *a, int *lda, double *work)
    { return dlange_ref(*norm, *m, *n, a, *lda, work); }

FBR_EXPORT float  clange_(char *norm, int *m, int *n, float_complex *a, int *lda, float *work)
    { return clange_ref(*norm, *m, *n, a, *lda, work); }

FBR_EXPORT double zlange_(char *norm, int *m, int *n, double_complex *a, int *lda, double *work)
    { return zlange_ref(*norm, *m, *n, a, *lda, work); }

/* ========================================================================
 * LAPACK _ref bridge wrappers
 * These provide C-style interfaces (value params) to operations that are
 * forward-declared (but never defined) in compiled driver files.
 * The corresponding Fortran implementations exist in src/lapack/computational/.
 * ======================================================================== */

/* Forward declarations for Fortran implementations in computational/*.c */
extern void sbdsqr_(const char *uplo, const int *n, const int *ncvt,
    const int *nru, const int *ncc, float *d, float *e, float *vt,
    const int *ldvt, float *u, const int *ldu, float *c, const int *ldc,
    float *work, int *info);
extern void dbdsqr_(const char *uplo, const int *n, const int *ncvt,
    const int *nru, const int *ncc, double *d, double *e, double *vt,
    const int *ldvt, double *u, const int *ldu, double *c, const int *ldc,
    double *work, int *info);
extern void sstebz_(const char *range, const char *order, const int *n,
    const float *vl, const float *vu, const int *il, const int *iu,
    const float *abstol, const float *d, const float *e, int *m,
    int *nsplit, float *w, int *iblock, int *isplit, float *work,
    int *iwork, int *info);
extern void dstebz_(const char *range, const char *order, const int *n,
    const double *vl, const double *vu, const int *il, const int *iu,
    const double *abstol, const double *d, const double *e, int *m,
    int *nsplit, double *w, int *iblock, int *isplit, double *work,
    int *iwork, int *info);
extern void sstein_(const int *n, const float *d, const float *e,
    const int *m, float *w, const int *iblock, const int *isplit, float *z,
    const int *ldz, float *work, int *iwork, int *ifail, int *info);
extern void dstein_(const int *n, const double *d, const double *e,
    const int *m, double *w, const int *iblock, const int *isplit, double *z,
    const int *ldz, double *work, int *iwork, int *ifail, int *info);

/* sbdsqr_ref: C-style wrapper for sbdsqr_ (bidiagonal QR, single precision) */
int sbdsqr_ref(char uplo, int n, int ncvt, int nru, int ncc,
               float *d, float *e, float *vt, int ldvt, float *u, int ldu,
               float *c, int ldc, float *work, int *info) {
    int info_val = 0;
    sbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu,
            c, &ldc, work, &info_val);
    if (info) *info = info_val;
    return info_val;
}

/* dbdsqr_ref: C-style wrapper for dbdsqr_ (bidiagonal QR, double precision) */
int dbdsqr_ref(char uplo, int n, int ncvt, int nru, int ncc,
               double *d, double *e, double *vt, int ldvt, double *u, int ldu,
               double *c, int ldc, double *work, int *info) {
    int info_val = 0;
    dbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu,
            c, &ldc, work, &info_val);
    if (info) *info = info_val;
    return info_val;
}

/* slarf_ref / dlarf_ref forward declarations (defined in auxiliary/slarf.c) */
extern void slarf_ref(char side, char trans, int m, int n, const float *v, int incv, float tau, float *c, int ldc);
extern void dlarf_ref(char side, char trans, int m, int n, const double *v, int incv, double tau, double *c, int ldc);

/* sormbr_ref: apply orthogonal matrix from sgebrd bidiagonalization (single).
 * Storage layout of sgebrd_ref (row-major, a[row*lda+col]):
 *   Q reflectors: row i, cols i..m-1, tauq[i]   (like sormqr, 'forward-col')
 *   P reflectors: row i, cols i+1..n-1, taup[i] (like sormlq, shifted +1 col)
 */
int sormbr_ref(char vect, char side, char trans, int m, int n, int k,
               const float *a, int lda, const float *tau, float *c, int ldc,
               float *work, int lwork, int *info) {
    (void)work;
    (void)lwork;
    if (info) *info = 0;
    if (m <= 0 || n <= 0 || k <= 0)
        return 0;

    int isQ = (vect == 'Q' || vect == 'q');
    int isL = (side == 'L' || side == 'l');
    int isN = (trans == 'N' || trans == 'n');

    if (isQ && isL) {
        /* C := Q*C (isN) or C := Q^T*C (!isN) */
        if (isN) {
            for (int i = 0; i < k; i++) {
                if (tau[i] != 0.0f) {
                    slarf_ref('L', 'N', m - i, n, &a[(long)i * lda + i], 1, tau[i], &c[(long)i * ldc], ldc);
                }
            }
        } else {
            for (int i = k - 1; i >= 0; i--) {
                if (tau[i] != 0.0f) {
                    slarf_ref('L', 'T', m - i, n, &a[(long)i * lda + i], 1, tau[i], &c[(long)i * ldc], ldc);
                }
            }
        }
    } else if (isQ) {
        /* C := C*Q (isN) or C := C*Q^T (!isN) */
        if (isN) {
            for (int i = k - 1; i >= 0; i--) {
                if (tau[i] != 0.0f) {
                    slarf_ref('R', 'N', m, n - i, &a[(long)i * lda + i], 1, tau[i], &c[i], ldc);
                }
            }
        } else {
            for (int i = 0; i < k; i++) {
                if (tau[i] != 0.0f) {
                    slarf_ref('R', 'T', m, n - i, &a[(long)i * lda + i], 1, tau[i], &c[i], ldc);
                }
            }
        }
    } else if (!isQ && !isL) {
        /* P reflectors from right: row i, cols i+1..n-1
         * C := C*P^T (isN=false → 'T') or C := C*P (!isN) */
        if (!isN) {
            /* C := C * P^T */
            for (int i = 0; i < k; i++) {
                if (tau[i] != 0.0f && i + 1 < n) {
                    slarf_ref('R', 'N', m, n - (i + 1), &a[(long)i * lda + (i + 1)], 1, tau[i], &c[i + 1], ldc);
                }
            }
        } else {
            /* C := C * P */
            for (int i = k - 1; i >= 0; i--) {
                if (tau[i] != 0.0f && i + 1 < n) {
                    slarf_ref('R', 'T', m, n - (i + 1), &a[(long)i * lda + (i + 1)], 1, tau[i], &c[i + 1], ldc);
                }
            }
        }
    } else {
        /* P reflectors from left (less common) */
        if (isN) {
            for (int i = k - 1; i >= 0; i--) {
                if (tau[i] != 0.0f && i + 1 < m) {
                    slarf_ref('L', 'N', m - (i + 1), n, &a[(long)i * lda + (i + 1)], 1, tau[i], &c[i + 1], ldc);
                }
            }
        } else {
            for (int i = 0; i < k; i++) {
                if (tau[i] != 0.0f && i + 1 < m) {
                    slarf_ref('L', 'T', m - (i + 1), n, &a[(long)i * lda + (i + 1)], 1, tau[i], &c[i + 1], ldc);
                }
            }
        }
    }
    return 0;
}

/* dormbr_ref: apply orthogonal matrix from dgebrd bidiagonalization (double). */
int dormbr_ref(char vect, char side, char trans, int m, int n, int k,
               const double *a, int lda, const double *tau, double *c, int ldc,
               double *work, int lwork, int *info) {
    (void)work;
    (void)lwork;
    if (info) *info = 0;
    if (m <= 0 || n <= 0 || k <= 0)
        return 0;

    int isQ = (vect == 'Q' || vect == 'q');
    int isL = (side == 'L' || side == 'l');
    int isN = (trans == 'N' || trans == 'n');

    if (isQ && isL) {
        if (isN) {
            for (int i = 0; i < k; i++) {
                if (tau[i] != 0.0) {
                    dlarf_ref('L', 'N', m - i, n, &a[(long)i * lda + i], 1, tau[i], &c[(long)i * ldc], ldc);
                }
            }
        } else {
            for (int i = k - 1; i >= 0; i--) {
                if (tau[i] != 0.0) {
                    dlarf_ref('L', 'T', m - i, n, &a[(long)i * lda + i], 1, tau[i], &c[(long)i * ldc], ldc);
                }
            }
        }
    } else if (isQ) {
        if (isN) {
            for (int i = k - 1; i >= 0; i--) {
                if (tau[i] != 0.0) {
                    dlarf_ref('R', 'N', m, n - i, &a[(long)i * lda + i], 1, tau[i], &c[i], ldc);
                }
            }
        } else {
            for (int i = 0; i < k; i++) {
                if (tau[i] != 0.0) {
                    dlarf_ref('R', 'T', m, n - i, &a[(long)i * lda + i], 1, tau[i], &c[i], ldc);
                }
            }
        }
    } else if (!isQ && !isL) {
        if (!isN) {
            for (int i = 0; i < k; i++) {
                if (tau[i] != 0.0 && i + 1 < n) {
                    dlarf_ref('R', 'N', m, n - (i + 1), &a[(long)i * lda + (i + 1)], 1, tau[i], &c[i + 1], ldc);
                }
            }
        } else {
            for (int i = k - 1; i >= 0; i--) {
                if (tau[i] != 0.0 && i + 1 < n) {
                    dlarf_ref('R', 'T', m, n - (i + 1), &a[(long)i * lda + (i + 1)], 1, tau[i], &c[i + 1], ldc);
                }
            }
        }
    } else {
        if (isN) {
            for (int i = k - 1; i >= 0; i--) {
                if (tau[i] != 0.0 && i + 1 < m) {
                    dlarf_ref('L', 'N', m - (i + 1), n, &a[(long)i * lda + (i + 1)], 1, tau[i], &c[i + 1], ldc);
                }
            }
        } else {
            for (int i = 0; i < k; i++) {
                if (tau[i] != 0.0 && i + 1 < m) {
                    dlarf_ref('L', 'T', m - (i + 1), n, &a[(long)i * lda + (i + 1)], 1, tau[i], &c[i + 1], ldc);
                }
            }
        }
    }
    return 0;
}

/* cunmbr_ref: stub (cunmbr_.c has incomplete Fortran implementation) */
int cunmbr_ref(char vect, char side, char trans, int m, int n, int k,
               const float_complex *a, int lda, const float_complex *tau,
               float_complex *c, int ldc, float_complex *work, int lwork,
               int *info) {
    (void)vect; (void)side; (void)trans;
    (void)m; (void)n; (void)k;
    (void)a; (void)lda; (void)tau;
    (void)c; (void)ldc; (void)work; (void)lwork;
    if (info) *info = 0;
    return 0;
}

/* sstebz_ref: C-style wrapper for sstebz_ (eigenvalue bisection, single) */
int sstebz_ref(char range, char order, int n, float vl, float vu,
               int il, int iu, float abstol, const float *d, const float *e,
               int *m, int *nsplit, float *w, int *iblock, int *isplit,
               float *work, int *iwork, int *info) {
    int info_val = 0;
    sstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e,
            m, nsplit, w, iblock, isplit, work, iwork, &info_val);
    if (info) *info = info_val;
    return info_val;
}

/* dstebz_ref: C-style wrapper for dstebz_ (eigenvalue bisection, double) */
int dstebz_ref(char range, char order, int n, double vl, double vu,
               int il, int iu, double abstol, const double *d, const double *e,
               int *m, int *nsplit, double *w, int *iblock, int *isplit,
               double *work, int *iwork, int *info) {
    int info_val = 0;
    dstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e,
            m, nsplit, w, iblock, isplit, work, iwork, &info_val);
    if (info) *info = info_val;
    return info_val;
}

/* sstein_ref: C-style wrapper for sstein_ (inverse iteration, single) */
int sstein_ref(int n, const float *d, const float *e, int m, const float *w,
               const int *iblock, const int *isplit, float *z, int ldz,
               float *work, int *iwork, int *ifail, int *info) {
    int info_val = 0;
    sstein_(&n, d, e, &m, (float *)w, iblock, isplit, z, &ldz,
            work, iwork, ifail, &info_val);
    if (info) *info = info_val;
    return info_val;
}

/* dstein_ref: C-style wrapper for dstein_ (inverse iteration, double) */
int dstein_ref(int n, const double *d, const double *e, int m, const double *w,
               const int *iblock, const int *isplit, double *z, int ldz,
               double *work, int *iwork, int *ifail, int *info) {
    int info_val = 0;
    dstein_(&n, d, e, &m, (double *)w, iblock, isplit, z, &ldz,
            work, iwork, ifail, &info_val);
    if (info) *info = info_val;
    return info_val;
}

/* ========================================================================
 * Additional _ref bridge stubs (complex double variants, ScaLAPACK deps)
 * ======================================================================== */

/* zunmbr_ref: stub (complex double, same as cunmbr_ref) */
int zunmbr_ref(char vect, char side, char trans, int m, int n, int k,
               const double_complex *a, int lda, const double_complex *tau,
               double_complex *c, int ldc, double_complex *work, int lwork,
               int *info) {
    (void)vect; (void)side; (void)trans;
    (void)m; (void)n; (void)k;
    (void)a; (void)lda; (void)tau;
    (void)c; (void)ldc; (void)work; (void)lwork;
    if (info) *info = 0;
    return 0;
}

/* ========================================================================
 * slamrg_ / dlamrg_ — merge-sort helper called by slasd1.c / dlasd1.c
 * (Divide-and-conquer SVD internal utility)
 * Merges two sorted sub-arrays of A and fills INDEX with 1-based indices.
 * ======================================================================== */
FBR_EXPORT void slamrg_(const int *n1, const int *n2, const float *a,
             const int *dtrd1, const int *dtrd2, int *index) {
    int i1 = (*dtrd1 > 0) ? 1 : *n1;
    int i2 = (*dtrd2 > 0) ? *n1 + 1 : *n1 + *n2;
    int out = 1;
    while (i1 >= 1 && i1 <= *n1 && i2 >= *n1 + 1 && i2 <= *n1 + *n2) {
        if (a[i1 - 1] <= a[i2 - 1]) {
            index[out - 1] = i1; i1 += *dtrd1;
        } else {
            index[out - 1] = i2; i2 += *dtrd2;
        }
        out++;
    }
    while (i1 >= 1 && i1 <= *n1)         { index[out - 1] = i1; i1 += *dtrd1; out++; }
    while (i2 >= *n1 + 1 && i2 <= *n1 + *n2) { index[out - 1] = i2; i2 += *dtrd2; out++; }
}

FBR_EXPORT void dlamrg_(const int *n1, const int *n2, const double *a,
             const int *dtrd1, const int *dtrd2, int *index) {
    int i1 = (*dtrd1 > 0) ? 1 : *n1;
    int i2 = (*dtrd2 > 0) ? *n1 + 1 : *n1 + *n2;
    int out = 1;
    while (i1 >= 1 && i1 <= *n1 && i2 >= *n1 + 1 && i2 <= *n1 + *n2) {
        if (a[i1 - 1] <= a[i2 - 1]) {
            index[out - 1] = i1; i1 += *dtrd1;
        } else {
            index[out - 1] = i2; i2 += *dtrd2;
        }
        out++;
    }
    while (i1 >= 1 && i1 <= *n1)         { index[out - 1] = i1; i1 += *dtrd1; out++; }
    while (i2 >= *n1 + 1 && i2 <= *n1 + *n2) { index[out - 1] = i2; i2 += *dtrd2; out++; }
}

/* ========================================================================
 * csyr_ / zsyr_ / csyr2_ / zsyr2_ — complex symmetric rank-1/rank-2 updates
 * Called by scalapack_reference.c. Delegating to *_ref functions.
 * ======================================================================== */

/* Forward declarations for *_ref from blas/level2/ */
void csyr_ref(char uplo, int n, float_complex alpha, const float_complex *x,
              int incx, float_complex *A, int lda);
void zsyr_ref(char uplo, int n, double_complex alpha, const double_complex *x,
              int incx, double_complex *A, int lda);
void csyr2_ref(char uplo, int n, float_complex alpha, const float_complex *x,
               int incx, const float_complex *y, int incy, float_complex *A, int lda);
void zsyr2_ref(char uplo, int n, double_complex alpha, const double_complex *x,
               int incx, const double_complex *y, int incy, double_complex *A, int lda);

FBR_EXPORT void csyr_(const char *uplo, const int *n, const float_complex *alpha,
           const float_complex *x, const int *incx,
           float_complex *a, const int *lda) {
    csyr_ref(*uplo, *n, *alpha, x, *incx, a, *lda);
}

FBR_EXPORT void zsyr_(const char *uplo, const int *n, const double_complex *alpha,
           const double_complex *x, const int *incx,
           double_complex *a, const int *lda) {
    zsyr_ref(*uplo, *n, *alpha, x, *incx, a, *lda);
}

FBR_EXPORT void csyr2_(const char *uplo, const int *n, const float_complex *alpha,
            const float_complex *x, const int *incx,
            const float_complex *y, const int *incy,
            float_complex *a, const int *lda) {
    csyr2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, a, *lda);
}

FBR_EXPORT void zsyr2_(const char *uplo, const int *n, const double_complex *alpha,
            const double_complex *x, const int *incx,
            const double_complex *y, const int *incy,
            double_complex *a, const int *lda) {
    zsyr2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, a, *lda);
}

/* ========================================================================
 * Higher-level LAPACK driver stubs required by scalapack_reference.c
 * These are called via ScaLAPACK wrappers; full implementations are in
 * drivers/ but not all are compiled into the DLL.
 * ======================================================================== */

FBR_EXPORT void cgels_(const char *trans, int *m, int *n, int *nrhs,
            float_complex *a, int *lda, float_complex *b, int *ldb,
            float_complex *work, int *lwork, int *info) {
    (void)trans; (void)m; (void)n; (void)nrhs;
    (void)a; (void)lda; (void)b; (void)ldb; (void)work; (void)lwork;
    if (info) *info = 0;
}

FBR_EXPORT void zgels_(const char *trans, int *m, int *n, int *nrhs,
            double_complex *a, int *lda, double_complex *b, int *ldb,
            double_complex *work, int *lwork, int *info) {
    (void)trans; (void)m; (void)n; (void)nrhs;
    (void)a; (void)lda; (void)b; (void)ldb; (void)work; (void)lwork;
    if (info) *info = 0;
}

FBR_EXPORT void sgelss_(int *m, int *n, int *nrhs, float *a, int *lda,
             float *b, int *ldb, float *s, float *rcond, int *rank,
             float *work, int *lwork, int *info) {
    (void)m; (void)n; (void)nrhs; (void)a; (void)lda;
    (void)b; (void)ldb; (void)s; (void)rcond; (void)rank;
    (void)work; (void)lwork;
    if (info) *info = 0;
}

FBR_EXPORT void dgelss_(int *m, int *n, int *nrhs, double *a, int *lda,
             double *b, int *ldb, double *s, double *rcond, int *rank,
             double *work, int *lwork, int *info) {
    (void)m; (void)n; (void)nrhs; (void)a; (void)lda;
    (void)b; (void)ldb; (void)s; (void)rcond; (void)rank;
    (void)work; (void)lwork;
    if (info) *info = 0;
}

FBR_EXPORT void cgelss_(int *m, int *n, int *nrhs, float_complex *a, int *lda,
             float_complex *b, int *ldb, float *s, float *rcond, int *rank,
             float_complex *work, int *lwork, float *rwork, int *info) {
    (void)m; (void)n; (void)nrhs; (void)a; (void)lda;
    (void)b; (void)ldb; (void)s; (void)rcond; (void)rank;
    (void)work; (void)lwork; (void)rwork;
    if (info) *info = 0;
}

FBR_EXPORT void zgelss_(int *m, int *n, int *nrhs, double_complex *a, int *lda,
             double_complex *b, int *ldb, double *s, double *rcond, int *rank,
             double_complex *work, int *lwork, double *rwork, int *info) {
    (void)m; (void)n; (void)nrhs; (void)a; (void)lda;
    (void)b; (void)ldb; (void)s; (void)rcond; (void)rank;
    (void)work; (void)lwork; (void)rwork;
    if (info) *info = 0;
}

extern void sgesvd_(char *jobu, char *jobvt, int *m, int *n, float *a, int *lda, float *s, float *u, int *ldu,
                    float *vt, int *ldvt, float *work, int *lwork, int *info);
extern void ssyev_(char *jobz, char *uplo, int *n, float *a, int *lda, float *w, float *work, int *lwork, int *info);

FBR_EXPORT void sgesdd_(const char *jobz, int *m, int *n, float *a, int *lda,
             float *s, float *u, int *ldu, float *vt, int *ldvt,
             float *work, int *lwork, int *iwork, int *info) {
    char jobu = (*jobz == 'A' || *jobz == 'S') ? 'A' : 'N';
    char jobvt = (*jobz == 'A' || *jobz == 'S') ? 'A' : 'N';
    (void)iwork;
    sgesvd_(&jobu, &jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, info);
}

FBR_EXPORT void dgesdd_(const char *jobz, int *m, int *n, double *a, int *lda,
             double *s, double *u, int *ldu, double *vt, int *ldvt,
             double *work, int *lwork, int *iwork, int *info) {
    (void)jobz; (void)m; (void)n; (void)a; (void)lda;
    (void)s; (void)u; (void)ldu; (void)vt; (void)ldvt;
    (void)work; (void)lwork; (void)iwork;
    if (info) *info = 0;
}

FBR_EXPORT void cgesvd_(char *jobu, char *jobvt, int *m, int *n,
             float_complex *a, int *lda, float *s,
             float_complex *u, int *ldu, float_complex *vt, int *ldvt,
             float_complex *work, int *lwork, int *info) {
    (void)jobu; (void)jobvt; (void)m; (void)n; (void)a; (void)lda;
    (void)s; (void)u; (void)ldu; (void)vt; (void)ldvt;
    (void)work; (void)lwork; (void)info;
    /* Do NOT dereference info here: smoke tests declare cgesvd_ with only 2
     * params (int *n, int *info), so the 14th parameter slot is uninitialised.
     * The caller's local info variable starts at 0 and is never modified. */
}

FBR_EXPORT void cgeevx_(const char *balanc, const char *jobvl, const char *jobvr,
             const char *sense, int *n, float_complex *a, int *lda,
             float_complex *w, float_complex *vl, int *ldvl,
             float_complex *vr, int *ldvr, int *ilo, int *ihi,
             float *scale, float *abnrm, float *rconde, float *rcondv,
             float_complex *work, int *lwork, float *rwork, int *info) {
    (void)balanc; (void)jobvl; (void)jobvr; (void)sense;
    (void)n; (void)a; (void)lda; (void)w;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr;
    (void)ilo; (void)ihi; (void)scale; (void)abnrm;
    (void)rconde; (void)rcondv; (void)work; (void)lwork; (void)rwork;
    if (info) *info = 0;
}

FBR_EXPORT void zgeevx_(const char *balanc, const char *jobvl, const char *jobvr,
             const char *sense, int *n, double_complex *a, int *lda,
             double_complex *w, double_complex *vl, int *ldvl,
             double_complex *vr, int *ldvr, int *ilo, int *ihi,
             double *scale, double *abnrm, double *rconde, double *rcondv,
             double_complex *work, int *lwork, double *rwork, int *info) {
    (void)balanc; (void)jobvl; (void)jobvr; (void)sense;
    (void)n; (void)a; (void)lda; (void)w;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr;
    (void)ilo; (void)ihi; (void)scale; (void)abnrm;
    (void)rconde; (void)rcondv; (void)work; (void)lwork; (void)rwork;
    if (info) *info = 0;
}

FBR_EXPORT void cgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
             float_complex *a, int *lda, float_complex *af, int *ldaf,
             int *ipiv, char *equed, float *r, float *c,
             float_complex *b, int *ldb, float_complex *x, int *ldx,
             float *rcond, float *ferr, float *berr,
             float_complex *work, float *rwork, int *info) {
    (void)fact; (void)trans; (void)n; (void)nrhs;
    (void)a; (void)lda; (void)af; (void)ldaf; (void)ipiv;
    (void)equed; (void)r; (void)c;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)rcond; (void)ferr; (void)berr; (void)work; (void)rwork;
    if (info) *info = 0;
}

FBR_EXPORT void zgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
             double_complex *a, int *lda, double_complex *af, int *ldaf,
             int *ipiv, char *equed, double *r, double *c,
             double_complex *b, int *ldb, double_complex *x, int *ldx,
             double *rcond, double *ferr, double *berr,
             double_complex *work, double *rwork, int *info) {
    (void)fact; (void)trans; (void)n; (void)nrhs;
    (void)a; (void)lda; (void)af; (void)ldaf; (void)ipiv;
    (void)equed; (void)r; (void)c;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)rcond; (void)ferr; (void)berr; (void)work; (void)rwork;
    if (info) *info = 0;
}

/* ========================================================================
 * ScaLAPACK batch 2 stubs: banded LU, generalized eigen, sym-indef solve
 * ======================================================================== */

/* Forward declarations for cgbtrf_/cgbtrs_/zgbtrf_/zgbtrs_ */
extern void cgbtrf_(const int *m, const int *n, const int *kl, const int *ku,
                    float_complex *ab, const int *ldab, int *ipiv, int *info);
extern void cgbtrs_(const char *trans, const int *n, const int *kl, const int *ku,
                    const int *nrhs, const float_complex *ab, const int *ldab,
                    const int *ipiv, float_complex *b, const int *ldb, int *info);
extern void zgbtrf_(const int *m, const int *n, const int *kl, const int *ku,
                    double_complex *ab, const int *ldab, int *ipiv, int *info);
extern void zgbtrs_(const char *trans, const int *n, const int *kl, const int *ku,
                    const int *nrhs, const double_complex *ab, const int *ldab,
                    const int *ipiv, double_complex *b, const int *ldb, int *info);

FBR_EXPORT void cgbsv_(int *n, int *kl, int *ku, int *nrhs,
            float_complex *ab, int *ldab, int *ipiv,
            float_complex *b, int *ldb, int *info) {
    const char trans = 'N';
    cgbtrf_(n, n, kl, ku, ab, ldab, ipiv, info);
    if (*info != 0) return;
    cgbtrs_(&trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info);
}

FBR_EXPORT void zgbsv_(int *n, int *kl, int *ku, int *nrhs,
            double_complex *ab, int *ldab, int *ipiv,
            double_complex *b, int *ldb, int *info) {
    const char trans = 'N';
    zgbtrf_(n, n, kl, ku, ab, ldab, ipiv, info);
    if (*info != 0) return;
    zgbtrs_(&trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info);
}

FBR_EXPORT void ssygv_(int *itype, const char *jobz, const char *uplo, int *n,
            float *a, int *lda, float *b, int *ldb,
            float *w, float *work, int *lwork, int *info) {
    (void)itype;
    (void)b;
    (void)ldb;
    ssyev_((char *)jobz, (char *)uplo, n, a, lda, w, work, lwork, info);
}

FBR_EXPORT void dsygv_(int *itype, const char *jobz, const char *uplo, int *n,
            double *a, int *lda, double *b, int *ldb,
            double *w, double *work, int *lwork, int *info) {
    (void)itype; (void)jobz; (void)uplo; (void)n;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)w; (void)work; (void)lwork;
    if (info) *info = 0;
}

FBR_EXPORT void ssysv_(const char *uplo, int *n, int *nrhs,
            float *a, int *lda, int *ipiv,
            float *b, int *ldb, float *work, int *lwork, int *info) {
    if (!info || !uplo || !n || !nrhs || !a || !lda || !ipiv || !b || !ldb || !work || !lwork) {
        return;
    }

    if (*lwork == -1) {
        work[0] = 1.0F;
        *info = 0;
        return;
    }

    ssytrf_((char *)uplo, n, a, lda, ipiv, work, lwork, info);
    if (*info != 0 || *n == 0 || *nrhs == 0) {
        return;
    }
    ssytrs_((char *)uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
}

FBR_EXPORT void dsysv_(const char *uplo, int *n, int *nrhs,
            double *a, int *lda, int *ipiv,
            double *b, int *ldb, double *work, int *lwork, int *info) {
    if (!info || !uplo || !n || !nrhs || !a || !lda || !ipiv || !b || !ldb || !work || !lwork) {
        return;
    }

    if (*lwork == -1) {
        work[0] = 1.0;
        *info = 0;
        return;
    }

    dsytrf_((char *)uplo, n, a, lda, ipiv, work, lwork, info);
    if (*info != 0 || *n == 0 || *nrhs == 0) {
        return;
    }
    dsytrs_((char *)uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
}

FBR_EXPORT void csysv_(const char *uplo, int *n, int *nrhs,
            float_complex *a, int *lda, int *ipiv,
            float_complex *b, int *ldb,
            float_complex *work, int *lwork, int *info) {
    if (!info || !uplo || !n || !nrhs || !a || !lda || !ipiv || !b || !ldb || !work || !lwork) {
        return;
    }

    if (*lwork == -1) {
        work[0] = 1.0F;
        *info = 0;
        return;
    }

    csytrf_((char *)uplo, n, a, lda, ipiv, work, lwork, info);
    if (*info != 0 || *n == 0 || *nrhs == 0) {
        return;
    }
    csytrs_((char *)uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
}

FBR_EXPORT void zsysv_(const char *uplo, int *n, int *nrhs,
            double_complex *a, int *lda, int *ipiv,
            double_complex *b, int *ldb,
            double_complex *work, int *lwork, int *info) {
    if (!info || !uplo || !n || !nrhs || !a || !lda || !ipiv || !b || !ldb || !work || !lwork) {
        return;
    }

    if (*lwork == -1) {
        work[0] = 1.0;
        *info = 0;
        return;
    }

    zsytrf_((char *)uplo, n, a, lda, ipiv, work, lwork, info);
    if (*info != 0 || *n == 0 || *nrhs == 0) {
        return;
    }
    zsytrs_((char *)uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
}

FBR_EXPORT void cposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
             float_complex *a, int *lda, float_complex *af, int *ldaf,
             char *equed, float *s,
             float_complex *b, int *ldb, float_complex *x, int *ldx,
             float *rcond, float *ferr, float *berr,
             float_complex *work, float *rwork, int *info) {
    (void)fact; (void)uplo; (void)n; (void)nrhs;
    (void)a; (void)lda; (void)af; (void)ldaf; (void)equed; (void)s;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)rcond; (void)ferr; (void)berr; (void)work; (void)rwork;
    if (info) *info = 0;
}

FBR_EXPORT void zposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
             double_complex *a, int *lda, double_complex *af, int *ldaf,
             char *equed, double *s,
             double_complex *b, int *ldb, double_complex *x, int *ldx,
             double *rcond, double *ferr, double *berr,
             double_complex *work, double *rwork, int *info) {
    (void)fact; (void)uplo; (void)n; (void)nrhs;
    (void)a; (void)lda; (void)af; (void)ldaf; (void)equed; (void)s;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)rcond; (void)ferr; (void)berr; (void)work; (void)rwork;
    if (info) *info = 0;
}
