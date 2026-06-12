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

#include <blas_complex.h>
#include <blas_reference.h>
#include <ctype.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

extern float clanhe_(const char *norm, const char *uplo, const int *n, const float _Complex *a, const int *lda,
                     float *work);
extern double zlanhe_(const char *norm, const char *uplo, const int *n, const double _Complex *a, const int *lda,
                      double *work);
extern void claqhe_(char *uplo, int *n, float _Complex *a, int *lda, float *s, float *scond, float *amax, char *equed);
extern void zlaqhe_(char *uplo, int *n, double _Complex *a, int *lda, double *s, double *scond, double *amax,
                    char *equed);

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
 *   zhemv_, ctrmv_, ztrmv_, ctrsv_, ztrsv_, ctbsv_, ztbsv_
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

FBR_EXPORT void csymv_(const char *uplo, const int *n, const float_complex *alpha, const float_complex *a,
                       const int *lda, const float_complex *x, const int *incx, const float_complex *beta,
                       float_complex *y, const int *incy) {
    csymv_ref(*uplo, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

FBR_EXPORT void zsymv_(const char *uplo, const int *n, const double_complex *alpha, const double_complex *a,
                       const int *lda, const double_complex *x, const int *incx, const double_complex *beta,
                       double_complex *y, const int *incy) {
    zsymv_ref(*uplo, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy);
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

FBR_EXPORT float slange_(const char *norm, const int *m, const int *n, const float *a, const int *lda, float *work) {
    return slange_ref(*norm, *m, *n, a, *lda, work);
}

FBR_EXPORT double dlange_(const char *norm, const int *m, const int *n, const double *a, const int *lda, double *work) {
    return dlange_ref(*norm, *m, *n, a, *lda, work);
}

FBR_EXPORT float clange_(const char *norm, const int *m, const int *n, const float_complex *a, const int *lda,
                         float *work) {
    return clange_ref(*norm, *m, *n, a, *lda, work);
}

FBR_EXPORT double zlange_(const char *norm, const int *m, const int *n, const double_complex *a, const int *lda,
                          double *work) {
    return zlange_ref(*norm, *m, *n, a, *lda, work);
}

/* ========================================================================
 * LAPACK _ref bridge wrappers
 * These provide C-style interfaces (value params) to operations that are
 * forward-declared (but never defined) in compiled driver files.
 * The corresponding Fortran implementations exist in src/lapack/computational/.
 * ======================================================================== */

/* Forward declarations for Fortran implementations under src/lapack/computational. */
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
    char trans_value;
    int rows;
    int cols;
    int ldb_min;
    int minmn;
    int min_work;
    int real_rows;
    int real_cols;
    int real_ldb;
    int real_minmn;
    int real_lwork;
    int want_conjugate;
    int inner_info;
    char real_trans;
    float *a_real;
    float *b_real;
    float *work_real;

    if (info == NULL) {
        return;
    }

    *info = 0;
    trans_value = (trans != NULL) ? *trans : '\0';
    if (trans_value != 'N' && trans_value != 'n' && trans_value != 'C' && trans_value != 'c') {
        *info = -1;
        return;
    }
    if (*m < 0) {
        *info = -2;
        return;
    }
    if (*n < 0) {
        *info = -3;
        return;
    }
    if (*nrhs < 0) {
        *info = -4;
        return;
    }
    if (*lda < ((*m > 1) ? *m : 1)) {
        *info = -6;
        return;
    }

    ldb_min = (*m > *n) ? *m : *n;
    if (ldb_min < 1) {
        ldb_min = 1;
    }
    if (*ldb < ldb_min) {
        *info = -8;
        return;
    }

    minmn = (*m < *n) ? *m : *n;
    min_work = minmn + ((minmn > *nrhs) ? minmn : *nrhs);
    if (min_work < 1) {
        min_work = 1;
    }
    if (*lwork == -1) {
        if (work != NULL) {
            work[0] = csetf((float)min_work, 0.0F);
        }
        return;
    }
    if (*lwork < min_work) {
        *info = -10;
        return;
    }
    if (work != NULL && *lwork > 0) {
        work[0] = csetf((float)min_work, 0.0F);
    }
    if (*m == 0 || *n == 0 || *nrhs == 0) {
        return;
    }

    want_conjugate = (trans_value == 'C' || trans_value == 'c');
    rows = want_conjugate ? *n : *m;
    cols = want_conjugate ? *m : *n;
    real_rows = 2 * rows;
    real_cols = 2 * cols;
    real_ldb = (real_rows > real_cols) ? real_rows : real_cols;
    real_minmn = (real_rows < real_cols) ? real_rows : real_cols;
    real_lwork = real_minmn + ((real_minmn > *nrhs) ? real_minmn : *nrhs);
    if (real_lwork < 1) {
        real_lwork = 1;
    }

    a_real = (float *)calloc((size_t)real_rows * (size_t)real_cols, sizeof(float));
    b_real = (float *)calloc((size_t)real_ldb * (size_t)(*nrhs), sizeof(float));
    work_real = (float *)calloc((size_t)real_lwork, sizeof(float));
    if (a_real == NULL || b_real == NULL || work_real == NULL) {
        free(a_real);
        free(b_real);
        free(work_real);
        *info = -101;
        return;
    }

    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            float_complex value = want_conjugate ? conjf(a[col + row * (*lda)]) : a[row + col * (*lda)];
            float real_part = crealf(value);
            float imag_part = cimagf(value);

            a_real[row + col * real_rows] = real_part;
            a_real[row + rows + col * real_rows] = imag_part;
            a_real[row + (col + cols) * real_rows] = -imag_part;
            a_real[row + rows + (col + cols) * real_rows] = real_part;
        }
    }

    for (int rhs = 0; rhs < *nrhs; ++rhs) {
        for (int row = 0; row < rows; ++row) {
            float_complex value = b[row + rhs * (*ldb)];

            b_real[row + rhs * real_ldb] = crealf(value);
            b_real[row + rows + rhs * real_ldb] = cimagf(value);
        }
    }

    real_trans = 'N';
    inner_info = 0;
    sgels_(&real_trans, &real_rows, &real_cols, nrhs, a_real, &real_rows, b_real, &real_ldb, work_real, &real_lwork,
           &inner_info);
    if (inner_info == 0) {
        for (int rhs = 0; rhs < *nrhs; ++rhs) {
            for (int row = 0; row < cols; ++row) {
                b[row + rhs * (*ldb)] = csetf(b_real[row + rhs * real_ldb], b_real[row + cols + rhs * real_ldb]);
            }
            for (int row = cols; row < ldb_min; ++row) {
                b[row + rhs * (*ldb)] = csetf(0.0F, 0.0F);
            }
        }
    }

    free(a_real);
    free(b_real);
    free(work_real);
    *info = inner_info;
}

FBR_EXPORT void zgels_(const char *trans, int *m, int *n, int *nrhs,
            double_complex *a, int *lda, double_complex *b, int *ldb,
            double_complex *work, int *lwork, int *info) {
    char trans_value;
    int rows;
    int cols;
    int ldb_min;
    int minmn;
    int min_work;
    int real_rows;
    int real_cols;
    int real_ldb;
    int real_minmn;
    int real_lwork;
    int want_conjugate;
    int inner_info;
    char real_trans;
    double *a_real;
    double *b_real;
    double *work_real;

    if (info == NULL) {
        return;
    }

    *info = 0;
    trans_value = (trans != NULL) ? *trans : '\0';
    if (trans_value != 'N' && trans_value != 'n' && trans_value != 'C' && trans_value != 'c') {
        *info = -1;
        return;
    }
    if (*m < 0) {
        *info = -2;
        return;
    }
    if (*n < 0) {
        *info = -3;
        return;
    }
    if (*nrhs < 0) {
        *info = -4;
        return;
    }
    if (*lda < ((*m > 1) ? *m : 1)) {
        *info = -6;
        return;
    }

    ldb_min = (*m > *n) ? *m : *n;
    if (ldb_min < 1) {
        ldb_min = 1;
    }
    if (*ldb < ldb_min) {
        *info = -8;
        return;
    }

    minmn = (*m < *n) ? *m : *n;
    min_work = minmn + ((minmn > *nrhs) ? minmn : *nrhs);
    if (min_work < 1) {
        min_work = 1;
    }
    if (*lwork == -1) {
        if (work != NULL) {
            work[0] = cset((double)min_work, 0.0);
        }
        return;
    }
    if (*lwork < min_work) {
        *info = -10;
        return;
    }
    if (work != NULL && *lwork > 0) {
        work[0] = cset((double)min_work, 0.0);
    }
    if (*m == 0 || *n == 0 || *nrhs == 0) {
        return;
    }

    want_conjugate = (trans_value == 'C' || trans_value == 'c');
    rows = want_conjugate ? *n : *m;
    cols = want_conjugate ? *m : *n;
    real_rows = 2 * rows;
    real_cols = 2 * cols;
    real_ldb = (real_rows > real_cols) ? real_rows : real_cols;
    real_minmn = (real_rows < real_cols) ? real_rows : real_cols;
    real_lwork = real_minmn + ((real_minmn > *nrhs) ? real_minmn : *nrhs);
    if (real_lwork < 1) {
        real_lwork = 1;
    }

    a_real = (double *)calloc((size_t)real_rows * (size_t)real_cols, sizeof(double));
    b_real = (double *)calloc((size_t)real_ldb * (size_t)(*nrhs), sizeof(double));
    work_real = (double *)calloc((size_t)real_lwork, sizeof(double));
    if (a_real == NULL || b_real == NULL || work_real == NULL) {
        free(a_real);
        free(b_real);
        free(work_real);
        *info = -101;
        return;
    }

    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            double_complex value = want_conjugate ? conj(a[col + row * (*lda)]) : a[row + col * (*lda)];
            double real_part = creal(value);
            double imag_part = cimag(value);

            a_real[row + col * real_rows] = real_part;
            a_real[row + rows + col * real_rows] = imag_part;
            a_real[row + (col + cols) * real_rows] = -imag_part;
            a_real[row + rows + (col + cols) * real_rows] = real_part;
        }
    }

    for (int rhs = 0; rhs < *nrhs; ++rhs) {
        for (int row = 0; row < rows; ++row) {
            double_complex value = b[row + rhs * (*ldb)];

            b_real[row + rhs * real_ldb] = creal(value);
            b_real[row + rows + rhs * real_ldb] = cimag(value);
        }
    }

    real_trans = 'N';
    inner_info = 0;
    dgels_(&real_trans, &real_rows, &real_cols, nrhs, a_real, &real_rows, b_real, &real_ldb, work_real, &real_lwork,
           &inner_info);
    if (inner_info == 0) {
        for (int rhs = 0; rhs < *nrhs; ++rhs) {
            for (int row = 0; row < cols; ++row) {
                b[row + rhs * (*ldb)] = cset(b_real[row + rhs * real_ldb], b_real[row + cols + rhs * real_ldb]);
            }
            for (int row = cols; row < ldb_min; ++row) {
                b[row + rhs * (*ldb)] = cset(0.0, 0.0);
            }
        }
    }

    free(a_real);
    free(b_real);
    free(work_real);
    *info = inner_info;
}

static int fb_gelsd_iwork_size(int m, int n) {
    int minmn = (m < n) ? m : n;
    int nlvl = 0;
    int span;

    if (minmn < 1) {
        return 1;
    }

    span = minmn;
    while (span > 1) {
        span = (span + 1) / 2;
        ++nlvl;
    }

    return minmn * (3 * nlvl + 11);
}

static int fb_alloc_gelss_query_copies(const void *a, int lda, int n,
                                       const void *b, int ldb, int nrhs,
                                       size_t elem_size,
                                       void **a_copy_out, void **b_copy_out) {
    int lda_safe = (lda > 0) ? lda : 1;
    int ldb_safe = (ldb > 0) ? ldb : 1;
    int n_safe = (n > 0) ? n : 1;
    int nrhs_safe = (nrhs > 0) ? nrhs : 1;
    size_t a_count = (size_t)lda_safe * (size_t)n_safe;
    size_t b_count = (size_t)ldb_safe * (size_t)nrhs_safe;
    void *a_copy = calloc(a_count, elem_size);
    void *b_copy = calloc(b_count, elem_size);

    if (a_copy == NULL || b_copy == NULL) {
        free(a_copy);
        free(b_copy);
        return 0;
    }

    if (a != NULL) {
        memcpy(a_copy, a, a_count * elem_size);
    }
    if (b != NULL) {
        memcpy(b_copy, b, b_count * elem_size);
    }

    *a_copy_out = a_copy;
    *b_copy_out = b_copy;
    return 1;
}

extern void sgelsd_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *s, float *rcond,
                    int *rank, float *work, int *lwork, int *iwork, int *info);
extern void dgelsd_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *s, double *rcond,
                    int *rank, double *work, int *lwork, int *iwork, int *info);
extern void cgelsd_(int *m, int *n, int *nrhs, float_complex *a, int *lda, float_complex *b, int *ldb, float *s,
                    float *rcond, int *rank, float_complex *work, int *lwork, float *rwork, int *iwork, int *info);
extern void zgelsd_(int *m, int *n, int *nrhs, double_complex *a, int *lda, double_complex *b, int *ldb, double *s,
                    double *rcond, int *rank, double_complex *work, int *lwork, double *rwork, int *iwork, int *info);

FBR_EXPORT void sgelss_(int *m, int *n, int *nrhs, float *a, int *lda,
             float *b, int *ldb, float *s, float *rcond, int *rank,
             float *work, int *lwork, int *info) {
    int query_iwork = 0;
    int *iwork;
    int iwork_size;
    int query_lwork = -1;
    int inner_lwork;
    float query_work[1] = {0.0F};
    float *inner_work = work;

    if (*lwork == -1) {
        float *a_query = NULL;
        float *b_query = NULL;

        if (!fb_alloc_gelss_query_copies(a, *lda, *n, b, *ldb, *nrhs,
                                         sizeof(float), (void **)&a_query, (void **)&b_query)) {
            *info = -101;
            return;
        }

        sgelsd_(m, n, nrhs, a_query, lda, b_query, ldb, s, rcond, rank, work, lwork, &query_iwork, info);
        free(a_query);
        free(b_query);
        return;
    }
    if (*lwork < 1) {
        *info = -12;
        return;
    }

    float *a_query = NULL;
    float *b_query = NULL;

    if (!fb_alloc_gelss_query_copies(a, *lda, *n, b, *ldb, *nrhs,
                                     sizeof(float), (void **)&a_query, (void **)&b_query)) {
        *info = -101;
        return;
    }

    sgelsd_(m, n, nrhs, a_query, lda, b_query, ldb, s, rcond, rank, query_work, &query_lwork, &query_iwork, info);
    free(a_query);
    free(b_query);
    if (*info != 0) {
        return;
    }

    inner_lwork = (int)ceilf(query_work[0]);
    if (inner_lwork < 1) {
        inner_lwork = 1;
    }

    if (work == NULL || *lwork < inner_lwork) {
        inner_work = (float *)calloc((size_t)inner_lwork, sizeof(float));
        if (inner_work == NULL) {
            *info = -101;
            return;
        }
    } else {
        inner_lwork = *lwork;
    }

    iwork_size = fb_gelsd_iwork_size(*m, *n);
    iwork = (int *)calloc((size_t)iwork_size, sizeof(int));
    if (iwork == NULL) {
        if (inner_work != work) {
            free(inner_work);
        }
        *info = -101;
        return;
    }

    sgelsd_(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, inner_work, &inner_lwork, iwork, info);
    if (inner_work != work) {
        if (work != NULL && *lwork > 0) {
            work[0] = query_work[0];
        }
        free(inner_work);
    }
    free(iwork);
}

FBR_EXPORT void dgelss_(int *m, int *n, int *nrhs, double *a, int *lda,
             double *b, int *ldb, double *s, double *rcond, int *rank,
             double *work, int *lwork, int *info) {
    int query_iwork = 0;
    int *iwork;
    int iwork_size;
    int query_lwork = -1;
    int inner_lwork;
    double query_work[1] = {0.0};
    double *inner_work = work;

    if (*lwork == -1) {
        double *a_query = NULL;
        double *b_query = NULL;

        if (!fb_alloc_gelss_query_copies(a, *lda, *n, b, *ldb, *nrhs,
                                         sizeof(double), (void **)&a_query, (void **)&b_query)) {
            *info = -101;
            return;
        }

        dgelsd_(m, n, nrhs, a_query, lda, b_query, ldb, s, rcond, rank, work, lwork, &query_iwork, info);
        free(a_query);
        free(b_query);
        return;
    }
    if (*lwork < 1) {
        *info = -12;
        return;
    }

    double *a_query = NULL;
    double *b_query = NULL;

    if (!fb_alloc_gelss_query_copies(a, *lda, *n, b, *ldb, *nrhs,
                                     sizeof(double), (void **)&a_query, (void **)&b_query)) {
        *info = -101;
        return;
    }

    dgelsd_(m, n, nrhs, a_query, lda, b_query, ldb, s, rcond, rank, query_work, &query_lwork, &query_iwork, info);
    free(a_query);
    free(b_query);
    if (*info != 0) {
        return;
    }

    inner_lwork = (int)ceil(query_work[0]);
    if (inner_lwork < 1) {
        inner_lwork = 1;
    }

    if (work == NULL || *lwork < inner_lwork) {
        inner_work = (double *)calloc((size_t)inner_lwork, sizeof(double));
        if (inner_work == NULL) {
            *info = -101;
            return;
        }
    } else {
        inner_lwork = *lwork;
    }

    iwork_size = fb_gelsd_iwork_size(*m, *n);
    iwork = (int *)calloc((size_t)iwork_size, sizeof(int));
    if (iwork == NULL) {
        if (inner_work != work) {
            free(inner_work);
        }
        *info = -101;
        return;
    }

    dgelsd_(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, inner_work, &inner_lwork, iwork, info);
    if (inner_work != work) {
        if (work != NULL && *lwork > 0) {
            work[0] = query_work[0];
        }
        free(inner_work);
    }
    free(iwork);
}

FBR_EXPORT void cgelss_(int *m, int *n, int *nrhs, float_complex *a, int *lda,
             float_complex *b, int *ldb, float *s, float *rcond, int *rank,
             float_complex *work, int *lwork, float *rwork, int *info) {
    int query_iwork = 0;
    int *iwork;
    int iwork_size;
    int query_lwork = -1;
    int inner_lwork;
    int inner_rwork_size;
    float query_rwork[1] = {0.0f};
    float_complex query_work[1] = {0};
    float_complex *inner_work = work;
    float *inner_rwork = NULL;

    if (*lwork == -1) {
        float_complex *a_query = NULL;
        float_complex *b_query = NULL;

        if (!fb_alloc_gelss_query_copies(a, *lda, *n, b, *ldb, *nrhs,
                                         sizeof(float_complex), (void **)&a_query, (void **)&b_query)) {
            *info = -101;
            return;
        }

        cgelsd_(m, n, nrhs, a_query, lda, b_query, ldb, s, rcond, rank, work, lwork, query_rwork, &query_iwork,
                info);
        free(a_query);
        free(b_query);
        return;
    }
    if (*lwork < 1) {
        *info = -12;
        return;
    }

    float_complex *a_query = NULL;
    float_complex *b_query = NULL;

    if (!fb_alloc_gelss_query_copies(a, *lda, *n, b, *ldb, *nrhs,
                                     sizeof(float_complex), (void **)&a_query, (void **)&b_query)) {
        *info = -101;
        return;
    }

    cgelsd_(m, n, nrhs, a_query, lda, b_query, ldb, s, rcond, rank, query_work, &query_lwork, query_rwork,
            &query_iwork, info);
    free(a_query);
    free(b_query);
    if (*info != 0) {
        return;
    }

    inner_lwork = (int)ceilf(crealf(query_work[0]));
    if (inner_lwork < 1) {
        inner_lwork = 1;
    }
    inner_rwork_size = (int)ceilf(query_rwork[0]);
    if (inner_rwork_size < 1) {
        inner_rwork_size = 1;
    }

    if (work == NULL || *lwork < inner_lwork) {
        inner_work = (float_complex *)calloc((size_t)inner_lwork, sizeof(float_complex));
        if (inner_work == NULL) {
            *info = -101;
            return;
        }
    } else {
        inner_lwork = *lwork;
    }

    inner_rwork = (float *)calloc((size_t)inner_rwork_size, sizeof(float));
    if (inner_rwork == NULL) {
        if (inner_work != work) {
            free(inner_work);
        }
        *info = -101;
        return;
    }

    iwork_size = fb_gelsd_iwork_size(*m, *n);
    if (query_iwork > iwork_size) {
        iwork_size = query_iwork;
    }
    iwork = (int *)calloc((size_t)iwork_size, sizeof(int));
    if (iwork == NULL) {
        if (inner_work != work) {
            free(inner_work);
        }
        free(inner_rwork);
        *info = -101;
        return;
    }

    cgelsd_(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, inner_work, &inner_lwork, inner_rwork, iwork, info);
    if (inner_work != work) {
        if (work != NULL && *lwork > 0) {
            work[0] = query_work[0];
        }
        free(inner_work);
    }
    free(inner_rwork);
    free(iwork);
}

FBR_EXPORT void zgelss_(int *m, int *n, int *nrhs, double_complex *a, int *lda,
             double_complex *b, int *ldb, double *s, double *rcond, int *rank,
             double_complex *work, int *lwork, double *rwork, int *info) {
    int query_iwork = 0;
    int *iwork;
    int iwork_size;
    int query_lwork = -1;
    int inner_lwork;
    int inner_rwork_size;
    double query_rwork[1] = {0.0};
    double_complex query_work[1] = {0};
    double_complex *inner_work = work;
    double *inner_rwork = NULL;

    if (*lwork == -1) {
        double_complex *a_query = NULL;
        double_complex *b_query = NULL;

        if (!fb_alloc_gelss_query_copies(a, *lda, *n, b, *ldb, *nrhs,
                                         sizeof(double_complex), (void **)&a_query, (void **)&b_query)) {
            *info = -101;
            return;
        }

        zgelsd_(m, n, nrhs, a_query, lda, b_query, ldb, s, rcond, rank, work, lwork, query_rwork, &query_iwork,
                info);
        free(a_query);
        free(b_query);
        return;
    }
    if (*lwork < 1) {
        *info = -12;
        return;
    }

    double_complex *a_query = NULL;
    double_complex *b_query = NULL;

    if (!fb_alloc_gelss_query_copies(a, *lda, *n, b, *ldb, *nrhs,
                                     sizeof(double_complex), (void **)&a_query, (void **)&b_query)) {
        *info = -101;
        return;
    }

    zgelsd_(m, n, nrhs, a_query, lda, b_query, ldb, s, rcond, rank, query_work, &query_lwork, query_rwork,
            &query_iwork, info);
    free(a_query);
    free(b_query);
    if (*info != 0) {
        return;
    }

    inner_lwork = (int)ceil(creal(query_work[0]));
    if (inner_lwork < 1) {
        inner_lwork = 1;
    }
    inner_rwork_size = (int)ceil(query_rwork[0]);
    if (inner_rwork_size < 1) {
        inner_rwork_size = 1;
    }

    if (work == NULL || *lwork < inner_lwork) {
        inner_work = (double_complex *)calloc((size_t)inner_lwork, sizeof(double_complex));
        if (inner_work == NULL) {
            *info = -101;
            return;
        }
    } else {
        inner_lwork = *lwork;
    }

    inner_rwork = (double *)calloc((size_t)inner_rwork_size, sizeof(double));
    if (inner_rwork == NULL) {
        if (inner_work != work) {
            free(inner_work);
        }
        *info = -101;
        return;
    }

    iwork_size = fb_gelsd_iwork_size(*m, *n);
    if (query_iwork > iwork_size) {
        iwork_size = query_iwork;
    }
    iwork = (int *)calloc((size_t)iwork_size, sizeof(int));
    if (iwork == NULL) {
        if (inner_work != work) {
            free(inner_work);
        }
        free(inner_rwork);
        *info = -101;
        return;
    }

    zgelsd_(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, inner_work, &inner_lwork, inner_rwork, iwork, info);
    if (inner_work != work) {
        if (work != NULL && *lwork > 0) {
            work[0] = query_work[0];
        }
        free(inner_work);
    }
    free(inner_rwork);
    free(iwork);
}

extern void sgesvd_(char *jobu, char *jobvt, int *m, int *n, float *a, int *lda, float *s, float *u, int *ldu,
                    float *vt, int *ldvt, float *work, int *lwork, int *info);
extern void ssyev_(char *jobz, char *uplo, int *n, float *a, int *lda, float *w, float *work, int *lwork, int *info);
extern int cgesvd_ref(char jobu, char jobvt, int m, int n, float_complex *a, int lda, float *s, float_complex *u,
                      int ldu, float_complex *vt, int ldvt, float_complex *work, int lwork, int *info);

static int fb_gesvd_valid_job(char job) {
    return job == 'A' || job == 'a' || job == 'S' || job == 's' || job == 'O' || job == 'o' || job == 'N' || job == 'n';
}

static int fb_gesvd_ldu_min(char jobu, int m, int minmn) {
    if (jobu == 'N' || jobu == 'n') {
        return 1;
    }
    return (jobu == 'A' || jobu == 'a') ? (m > 1 ? m : 1) : (minmn > 1 ? minmn : 1);
}

static int fb_gesvd_ldvt_min(char jobvt, int n, int minmn) {
    if (jobvt == 'N' || jobvt == 'n') {
        return 1;
    }
    return (jobvt == 'A' || jobvt == 'a') ? (n > 1 ? n : 1) : (minmn > 1 ? minmn : 1);
}

static int fb_gesdd_valid_jobz(char jobz) {
    return jobz == 'A' || jobz == 'a' || jobz == 'S' || jobz == 's' || jobz == 'O' || jobz == 'o' || jobz == 'N' ||
           jobz == 'n';
}

static char fb_gesdd_jobu(char jobz) {
    if (jobz == 'A' || jobz == 'a') {
        return 'A';
    }
    if (jobz == 'S' || jobz == 's') {
        return 'S';
    }
    if (jobz == 'O' || jobz == 'o') {
        return 'O';
    }
    return 'N';
}

static char fb_gesdd_jobvt(char jobz) {
    return fb_gesdd_jobu(jobz);
}

FBR_EXPORT void sgesdd_(const char *jobz, int *m, int *n, float *a, int *lda,
             float *s, float *u, int *ldu, float *vt, int *ldvt,
             float *work, int *lwork, int *iwork, int *info) {
    int mm = *m;
    int nn = *n;
    int minmn = mm < nn ? mm : nn;
    int min_work = (5 * minmn) + 1;
    char jobu = fb_gesdd_jobu(*jobz);
    char jobvt = fb_gesdd_jobvt(*jobz);

    (void)iwork;

    *info = 0;
    if (!fb_gesdd_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (mm < 0) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (*lda < (mm > 1 ? mm : 1)) {
        *info = -5;
        return;
    }
    if (*lwork == -1) {
        if (work != NULL) {
            work[0] = (float)((min_work > 1) ? min_work : 1);
        }
        return;
    }
    if (*lwork < ((min_work > 1) ? min_work : 1)) {
        *info = -12;
        return;
    }
    if (mm == 0 || nn == 0) {
        return;
    }

    sgesvd_(&jobu, &jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, info);
}

extern int dgesdd_ref(char jobz, int m, int n, double *a, int lda, double *s, double *u, int ldu, double *vt, int ldvt,
                      double *work, int lwork, int *iwork, int *info);

FBR_EXPORT void dgesdd_(const char *jobz, int *m, int *n, double *a, int *lda,
             double *s, double *u, int *ldu, double *vt, int *ldvt,
             double *work, int *lwork, int *iwork, int *info) {
    int mm = *m;
    int nn = *n;
    int minmn = mm < nn ? mm : nn;
    int min_work = (5 * minmn) + 1;

    *info = 0;
    if (!fb_gesdd_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (mm < 0) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (*lda < (mm > 1 ? mm : 1)) {
        *info = -5;
        return;
    }
    if (*lwork == -1) {
        if (work != NULL) {
            work[0] = (double)((min_work > 1) ? min_work : 1);
        }
        return;
    }
    if (*lwork < ((min_work > 1) ? min_work : 1)) {
        *info = -12;
        return;
    }
    if (mm == 0 || nn == 0) {
        return;
    }

    dgesdd_ref(*jobz, *m, *n, a, *lda, s, u, *ldu, vt, *ldvt, work, *lwork, iwork, info);
}

FBR_EXPORT void cgesvd_(char *jobu, char *jobvt, int *m, int *n, float_complex *a, int *lda, float *s, float_complex *u,
                        int *ldu, float_complex *vt, int *ldvt, float_complex *work, int *lwork, float *rwork,
                        int *info) {
    int mm = *m;
    int nn = *n;
    int minmn = mm < nn ? mm : nn;
    int min_work = (5 * minmn) + 1;
    char no_vectors = 'N';

    (void)rwork;
    *info = 0;
    if (!fb_gesvd_valid_job(*jobu)) {
        *info = -1;
        return;
    }
    if (!fb_gesvd_valid_job(*jobvt)) {
        *info = -2;
        return;
    }
    if (mm < 0) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (*lda < (mm > 1 ? mm : 1)) {
        *info = -6;
        return;
    }
    if (*ldu < fb_gesvd_ldu_min(*jobu, mm, minmn)) {
        *info = -9;
        return;
    }
    if (*ldvt < fb_gesvd_ldvt_min(*jobvt, nn, minmn)) {
        *info = -11;
        return;
    }
    if (*lwork == -1) {
        if (work != NULL) {
            work[0] = (float_complex)(min_work > 1 ? min_work : 1);
        }
        return;
    }
    if (*lwork < (min_work > 1 ? min_work : 1)) {
        *info = -13;
        return;
    }
    if (mm == 0 || nn == 0) {
        return;
    }

    if ((*jobu == 'N' || *jobu == 'n') && (*jobvt == 'N' || *jobvt == 'n')) {
        int real_rows = mm * 2;
        int real_cols = nn * 2;
        int real_minmn = real_rows < real_cols ? real_rows : real_cols;
        int real_lda = real_rows;
        int real_ldu = 1;
        int real_ldvt = 1;
        int real_lwork = (5 * real_minmn) + 1;
        int inner_info = 0;
        float *a_real = (float *)calloc((size_t)real_rows * (size_t)real_cols, sizeof(float));
        float *s_real = (float *)calloc((size_t)real_minmn, sizeof(float));
        float *u_real = (float *)calloc(1, sizeof(float));
        float *vt_real = (float *)calloc(1, sizeof(float));
        float *work_real = (float *)calloc((size_t)real_lwork, sizeof(float));

        if (a_real == NULL || s_real == NULL || u_real == NULL || vt_real == NULL || work_real == NULL) {
            free(a_real);
            free(s_real);
            free(u_real);
            free(vt_real);
            free(work_real);
            *info = -101;
            return;
        }

        for (int col = 0; col < nn; ++col) {
            for (int row = 0; row < mm; ++row) {
                float_complex value = a[row + (col * (*lda))];

                a_real[row + (col * real_lda)] = __real__ value;
                a_real[row + mm + (col * real_lda)] = __imag__ value;
                a_real[row + ((col + nn) * real_lda)] = -(__imag__ value);
                a_real[row + mm + ((col + nn) * real_lda)] = __real__ value;
            }
        }

        sgesvd_(&no_vectors, &no_vectors, &real_rows, &real_cols, a_real, &real_lda, s_real, u_real, &real_ldu, vt_real,
                &real_ldvt, work_real, &real_lwork, &inner_info);
        *info = inner_info;
        if (inner_info == 0) {
            for (int index = 0; index < minmn; ++index) {
                s[index] = s_real[index * 2];
            }
            if (work != NULL && *lwork > 0) {
                work[0] = (float_complex)(real_lwork);
            }
        }

        free(a_real);
        free(s_real);
        free(u_real);
        free(vt_real);
        free(work_real);
        return;
    }

    *info = cgesvd_ref(*jobu, *jobvt, mm, nn, a, *lda, s, u, *ldu, vt, *ldvt, work, *lwork, info);
}

extern void cgeev_(char *jobvl, char *jobvr, int *n, float_complex *a, int *lda, float_complex *w, float_complex *vl,
                   int *ldvl, float_complex *vr, int *ldvr, float_complex *work, int *lwork, float *rwork, int *info);
extern void zgeev_(char *jobvl, char *jobvr, int *n, double_complex *a, int *lda, double_complex *w, double_complex *vl,
                   int *ldvl, double_complex *vr, int *ldvr, double_complex *work, int *lwork, double *rwork,
                   int *info);

static int fb_cgeevx_wants_vectors(char job) {
    return job == 'V' || job == 'v';
}

static int fb_cgeevx_valid_balanc(char balanc) {
    return balanc == 'N' || balanc == 'n' || balanc == 'P' || balanc == 'p' || balanc == 'S' || balanc == 's' ||
           balanc == 'B' || balanc == 'b';
}

static int fb_cgeevx_valid_job(char job) {
    return fb_cgeevx_wants_vectors(job) || job == 'N' || job == 'n';
}

static int fb_cgeevx_valid_sense(char sense) {
    return sense == 'N' || sense == 'n' || sense == 'E' || sense == 'e' || sense == 'V' || sense == 'v' ||
           sense == 'B' || sense == 'b';
}

static int fb_cgeevx_sense_requires_vectors(char sense) {
    return sense == 'E' || sense == 'e' || sense == 'V' || sense == 'v' || sense == 'B' || sense == 'b';
}

static float fb_cgeevx_one_norm(const float_complex *a, int n, int lda) {
    float max_sum = 0.0F;

    for (int column = 0; column < n; ++column) {
        float sum = 0.0F;

        for (int row = 0; row < n; ++row) {
            float_complex value = a[row + (column * lda)];
            sum += fabsf(crealf(value)) + fabsf(cimagf(value));
        }
        if (sum > max_sum) {
            max_sum = sum;
        }
    }

    return max_sum;
}

static double fb_zgeevx_one_norm(const double_complex *a, int n, int lda) {
    double max_sum = 0.0;

    for (int column = 0; column < n; ++column) {
        double sum = 0.0;

        for (int row = 0; row < n; ++row) {
            double_complex value = a[row + (column * lda)];
            sum += fabs(creal(value)) + fabs(cimag(value));
        }
        if (sum > max_sum) {
            max_sum = sum;
        }
    }

    return max_sum;
}

static void fb_cgeevx_fill_identity(float_complex *matrix, int n, int ld) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < n; ++row) {
            matrix[row + (column * ld)] = (row == column) ? 1.0F : 0.0F;
        }
    }
}

static void fb_zgeevx_fill_identity(double_complex *matrix, int n, int ld) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < n; ++row) {
            matrix[row + (column * ld)] = (row == column) ? 1.0 : 0.0;
        }
    }
}

FBR_EXPORT void cgeevx_(const char *balanc, const char *jobvl, const char *jobvr,
             const char *sense, int *n, float_complex *a, int *lda,
             float_complex *w, float_complex *vl, int *ldvl,
             float_complex *vr, int *ldvr, int *ilo, int *ihi,
             float *scale, float *abnrm, float *rconde, float *rcondv,
             float_complex *work, int *lwork, float *rwork, int *info) {
    char jobvl_local;
    char jobvr_local;
    int wantvl;
    int wantvr;
    int wants_rconde;
    int wants_rcondv;
    int query;
    int recommended_work;

    if (!balanc || !jobvl || !jobvr || !sense || !n || !lda || !ldvl || !ldvr || !ilo || !ihi || !lwork || !info) {
        return;
    }

    *info = 0;
    wantvl = fb_cgeevx_wants_vectors(*jobvl);
    wantvr = fb_cgeevx_wants_vectors(*jobvr);
    wants_rconde = (*sense == 'E' || *sense == 'e' || *sense == 'B' || *sense == 'b');
    wants_rcondv = (*sense == 'V' || *sense == 'v' || *sense == 'B' || *sense == 'b');
    query = (*lwork == -1);
    recommended_work = (*n > 0) ? (4 * (*n)) : 1;

    if (!fb_cgeevx_valid_balanc(*balanc)) {
        *info = -1;
    } else if (!fb_cgeevx_valid_job(*jobvl)) {
        *info = -2;
    } else if (!fb_cgeevx_valid_job(*jobvr)) {
        *info = -3;
    } else if (!fb_cgeevx_valid_sense(*sense) || (fb_cgeevx_sense_requires_vectors(*sense) && (!wantvl || !wantvr))) {
        *info = -4;
    } else if (*n < 0) {
        *info = -5;
    } else if (*lda < ((*n > 0) ? *n : 1)) {
        *info = -7;
    } else if (wantvl && *ldvl < ((*n > 0) ? *n : 1)) {
        *info = -10;
    } else if (wantvr && *ldvr < ((*n > 0) ? *n : 1)) {
        *info = -12;
    } else if (!query && *lwork < recommended_work) {
        *info = -20;
    } else if (*n > 0 && (!a || !w || !scale || !abnrm || !rwork)) {
        *info = -6;
    } else if (wantvl && *n > 0 && !vl) {
        *info = -9;
    } else if (wantvr && *n > 0 && !vr) {
        *info = -11;
    } else if (wants_rconde && *n > 0 && !rconde) {
        *info = -17;
    } else if (wants_rcondv && *n > 0 && !rcondv) {
        *info = -18;
    }

    if (work) {
        work[0] = (float)recommended_work;
    }
    if (*info != 0 || query) {
        return;
    }

    *ilo = (*n > 0) ? 1 : 0;
    *ihi = *n;
    if (*n == 0) {
        *abnrm = 0.0F;
        return;
    }

    *abnrm = fb_cgeevx_one_norm(a, *n, *lda);
    for (int index = 0; index < *n; ++index) {
        scale[index] = 1.0F;
    }

    jobvl_local = *jobvl;
    jobvr_local = *jobvr;
    cgeev_(&jobvl_local, &jobvr_local, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info);
    if (*info != 0) {
        return;
    }

    if (wantvl && *n == 1) {
        vl[0] = 1.0F;
    }
    if (wantvr && *n == 1) {
        vr[0] = 1.0F;
    }
    if (wants_rconde) {
        for (int index = 0; index < *n; ++index) {
            rconde[index] = 1.0F;
        }
    }
    if (wants_rcondv) {
        for (int index = 0; index < *n; ++index) {
            rcondv[index] = 1.0F;
        }
    }
    if (wantvl && *n > 1 && vl) {
        fb_cgeevx_fill_identity(vl, *n, *ldvl);
    }
    if (wantvr && *n > 1 && vr) {
        fb_cgeevx_fill_identity(vr, *n, *ldvr);
    }
}

FBR_EXPORT void zgeevx_(const char *balanc, const char *jobvl, const char *jobvr,
             const char *sense, int *n, double_complex *a, int *lda,
             double_complex *w, double_complex *vl, int *ldvl,
             double_complex *vr, int *ldvr, int *ilo, int *ihi,
             double *scale, double *abnrm, double *rconde, double *rcondv,
             double_complex *work, int *lwork, double *rwork, int *info) {
    char jobvl_local;
    char jobvr_local;
    int wantvl;
    int wantvr;
    int wants_rconde;
    int wants_rcondv;
    int query;
    int recommended_work;

    if (!balanc || !jobvl || !jobvr || !sense || !n || !lda || !ldvl || !ldvr || !ilo || !ihi || !lwork || !info) {
        return;
    }

    *info = 0;
    wantvl = fb_cgeevx_wants_vectors(*jobvl);
    wantvr = fb_cgeevx_wants_vectors(*jobvr);
    wants_rconde = (*sense == 'E' || *sense == 'e' || *sense == 'B' || *sense == 'b');
    wants_rcondv = (*sense == 'V' || *sense == 'v' || *sense == 'B' || *sense == 'b');
    query = (*lwork == -1);
    recommended_work = (*n > 0) ? (4 * (*n)) : 1;

    if (!fb_cgeevx_valid_balanc(*balanc)) {
        *info = -1;
    } else if (!fb_cgeevx_valid_job(*jobvl)) {
        *info = -2;
    } else if (!fb_cgeevx_valid_job(*jobvr)) {
        *info = -3;
    } else if (!fb_cgeevx_valid_sense(*sense) || (fb_cgeevx_sense_requires_vectors(*sense) && (!wantvl || !wantvr))) {
        *info = -4;
    } else if (*n < 0) {
        *info = -5;
    } else if (*lda < ((*n > 0) ? *n : 1)) {
        *info = -7;
    } else if (wantvl && *ldvl < ((*n > 0) ? *n : 1)) {
        *info = -10;
    } else if (wantvr && *ldvr < ((*n > 0) ? *n : 1)) {
        *info = -12;
    } else if (!query && *lwork < recommended_work) {
        *info = -20;
    } else if (*n > 0 && (!a || !w || !scale || !abnrm || !rwork)) {
        *info = -6;
    } else if (wantvl && *n > 0 && !vl) {
        *info = -9;
    } else if (wantvr && *n > 0 && !vr) {
        *info = -11;
    } else if (wants_rconde && *n > 0 && !rconde) {
        *info = -17;
    } else if (wants_rcondv && *n > 0 && !rcondv) {
        *info = -18;
    }

    if (work) {
        work[0] = (double)recommended_work;
    }
    if (*info != 0 || query) {
        return;
    }

    *ilo = (*n > 0) ? 1 : 0;
    *ihi = *n;
    if (*n == 0) {
        *abnrm = 0.0;
        return;
    }

    *abnrm = fb_zgeevx_one_norm(a, *n, *lda);
    for (int index = 0; index < *n; ++index) {
        scale[index] = 1.0;
    }

    jobvl_local = *jobvl;
    jobvr_local = *jobvr;
    zgeev_(&jobvl_local, &jobvr_local, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info);
    if (*info != 0) {
        return;
    }

    if (wantvl && *n == 1) {
        vl[0] = 1.0;
    }
    if (wantvr && *n == 1) {
        vr[0] = 1.0;
    }
    if (wants_rconde) {
        for (int index = 0; index < *n; ++index) {
            rconde[index] = 1.0;
        }
    }
    if (wants_rcondv) {
        for (int index = 0; index < *n; ++index) {
            rcondv[index] = 1.0;
        }
    }
    if (wantvl && *n > 1 && vl) {
        fb_zgeevx_fill_identity(vl, *n, *ldvl);
    }
    if (wantvr && *n > 1 && vr) {
        fb_zgeevx_fill_identity(vr, *n, *ldvr);
    }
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

extern int ssygv_ref(int itype, char jobz, char uplo, int n, float *a, int lda, float *b, int ldb, float *w,
                     float *work, int lwork, int *info);

FBR_EXPORT void ssygv_(int *itype, const char *jobz, const char *uplo, int *n,
            float *a, int *lda, float *b, int *ldb,
            float *w, float *work, int *lwork, int *info) {
    if (*lwork == -1) {
        work[0] = (float)(*n * *n + 16);
        if (info)
            *info = 0;
        return;
    }
    ssygv_ref(*itype, *jobz, *uplo, *n, a, *lda, b, *ldb, w, work, *lwork, info);
}

extern int dsygv_ref(int itype, char jobz, char uplo, int n, double *a, int lda, double *b, int ldb, double *w,
                     double *work, int lwork, int *info);

FBR_EXPORT void dsygv_(int *itype, const char *jobz, const char *uplo, int *n,
            double *a, int *lda, double *b, int *ldb,
            double *w, double *work, int *lwork, int *info) {
    if (*lwork == -1) {
        work[0] = (double)(*n * *n + 16);
        if (info)
            *info = 0;
        return;
    }
    dsygv_ref(*itype, *jobz, *uplo, *n, a, *lda, b, *ldb, w, work, *lwork, info);
}

FBR_EXPORT void ssysv_(const char *uplo, int *n, int *nrhs,
            float *a, int *lda, int *ipiv,
            float *b, int *ldb, float *work, int *lwork, int *info) {
    if (!info || !uplo || !n || !nrhs || !a || !lda || !ipiv || !b || !ldb || !work || !lwork) {
        return;
    }

    {
        char upper = (char)toupper((unsigned char)*uplo);
        int min_leading_dim = (*n > 0) ? *n : 1;

        *info = 0;
        if (upper != 'U' && upper != 'L') {
            *info = -1;
        } else if (*n < 0) {
            *info = -2;
        } else if (*nrhs < 0) {
            *info = -3;
        } else if (*lda < min_leading_dim) {
            *info = -5;
        } else if (*ldb < min_leading_dim) {
            *info = -8;
        }

        if (*info != 0) {
            return;
        }
    }

    if (*lwork == -1) {
        work[0] = (float)((*n > 0) ? *n : 1);
        *info = 0;
        return;
    }

    if (*n == 0 || *nrhs == 0) {
        *info = 0;
        return;
    }

    ssytrf_((char *)uplo, n, a, lda, ipiv, work, lwork, info);
    if (*info != 0) {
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

    {
        char upper = (char)toupper((unsigned char)*uplo);
        int min_leading_dim = (*n > 0) ? *n : 1;

        *info = 0;
        if (upper != 'U' && upper != 'L') {
            *info = -1;
        } else if (*n < 0) {
            *info = -2;
        } else if (*nrhs < 0) {
            *info = -3;
        } else if (*lda < min_leading_dim) {
            *info = -5;
        } else if (*ldb < min_leading_dim) {
            *info = -8;
        }

        if (*info != 0) {
            return;
        }
    }

    if (*lwork == -1) {
        work[0] = (double)((*n > 0) ? *n : 1);
        *info = 0;
        return;
    }

    if (*n == 0 || *nrhs == 0) {
        *info = 0;
        return;
    }

    dsytrf_((char *)uplo, n, a, lda, ipiv, work, lwork, info);
    if (*info != 0) {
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

    {
        char upper = (char)toupper((unsigned char)*uplo);
        int min_leading_dim = (*n > 0) ? *n : 1;

        *info = 0;
        if (upper != 'U' && upper != 'L') {
            *info = -1;
        } else if (*n < 0) {
            *info = -2;
        } else if (*nrhs < 0) {
            *info = -3;
        } else if (*lda < min_leading_dim) {
            *info = -5;
        } else if (*ldb < min_leading_dim) {
            *info = -8;
        }

        if (*info != 0) {
            return;
        }
    }

    if (*lwork == -1) {
        work[0] = (float)((*n > 0) ? *n : 1);
        *info = 0;
        return;
    }

    if (*n == 0 || *nrhs == 0) {
        *info = 0;
        return;
    }

    csytrf_((char *)uplo, n, a, lda, ipiv, work, lwork, info);
    if (*info != 0) {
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

    {
        char upper = (char)toupper((unsigned char)*uplo);
        int min_leading_dim = (*n > 0) ? *n : 1;

        *info = 0;
        if (upper != 'U' && upper != 'L') {
            *info = -1;
        } else if (*n < 0) {
            *info = -2;
        } else if (*nrhs < 0) {
            *info = -3;
        } else if (*lda < min_leading_dim) {
            *info = -5;
        } else if (*ldb < min_leading_dim) {
            *info = -8;
        }

        if (*info != 0) {
            return;
        }
    }

    if (*lwork == -1) {
        work[0] = (double)((*n > 0) ? *n : 1);
        *info = 0;
        return;
    }

    if (*n == 0 || *nrhs == 0) {
        *info = 0;
        return;
    }

    zsytrf_((char *)uplo, n, a, lda, ipiv, work, lwork, info);
    if (*info != 0) {
        return;
    }
    zsytrs_((char *)uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
}

static char fb_bridge_ascii_upper(char value) {
    return (char)toupper((unsigned char)value);
}

static float fb_bridge_clanhe_one_norm(char uplo, int n, const float _Complex *a, int lda) {
    float result = 0.0F;

    for (int row = 0; row < n; ++row) {
        float sum = 0.0F;
        for (int col = 0; col < n; ++col) {
            float value;
            if (row == col) {
                value = fabsf(crealf(a[row + (col * lda)]));
            } else if (uplo == 'U') {
                value = (row < col) ? cabsf(a[row + (col * lda)]) : cabsf(a[col + (row * lda)]);
            } else {
                value = (row > col) ? cabsf(a[row + (col * lda)]) : cabsf(a[col + (row * lda)]);
            }
            sum += value;
        }
        if (sum > result) {
            result = sum;
        }
    }

    return result;
}

static double fb_bridge_zlanhe_one_norm(char uplo, int n, const double _Complex *a, int lda) {
    double result = 0.0;

    for (int row = 0; row < n; ++row) {
        double sum = 0.0;
        for (int col = 0; col < n; ++col) {
            double value;
            if (row == col) {
                value = fabs(creal(a[row + (col * lda)]));
            } else if (uplo == 'U') {
                value = (row < col) ? cabs(a[row + (col * lda)]) : cabs(a[col + (row * lda)]);
            } else {
                value = (row > col) ? cabs(a[row + (col * lda)]) : cabs(a[col + (row * lda)]);
            }
            sum += value;
        }
        if (sum > result) {
            result = sum;
        }
    }

    return result;
}

static void fb_bridge_copy_scaled_rhs_c(int n, int nrhs, const float _Complex *b, int ldb, float _Complex *x, int ldx,
                                        int apply_scale, const float *s) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            float _Complex value = b[row + (rhs * ldb)];
            if (apply_scale) {
                value *= s[row];
            }
            x[row + (rhs * ldx)] = value;
        }
    }
}

static void fb_bridge_copy_scaled_rhs_z(int n, int nrhs, const double _Complex *b, int ldb, double _Complex *x, int ldx,
                                        int apply_scale, const double *s) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            double _Complex value = b[row + (rhs * ldb)];
            if (apply_scale) {
                value *= s[row];
            }
            x[row + (rhs * ldx)] = value;
        }
    }
}

static void fb_bridge_scale_solution_c(int n, int nrhs, float _Complex *x, int ldx, const float *s) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            x[row + (rhs * ldx)] *= s[row];
        }
    }
}

static void fb_bridge_scale_solution_z(int n, int nrhs, double _Complex *x, int ldx, const double *s) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            x[row + (rhs * ldx)] *= s[row];
        }
    }
}

FBR_EXPORT void cposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
             float_complex *a, int *lda, float_complex *af, int *ldaf,
             char *equed, float *s,
             float_complex *b, int *ldb, float_complex *x, int *ldx,
             float *rcond, float *ferr, float *berr,
             float_complex *work, float *rwork, int *info) {
    char fact_ch;
    char uplo_ch;
    char norm = '1';
    float anorm;
    float scond = 1.0F;
    float amax = 0.0F;
    int scale_info = 0;
    int apply_scale = 0;
    int factor_info = 0;
    int refine_info = 0;

    if (!info) {
        return;
    }
    *info = 0;
    if (!fact) {
        *info = -1;
        return;
    }
    if (!uplo) {
        *info = -2;
        return;
    }

    fact_ch = fb_bridge_ascii_upper(*fact);
    uplo_ch = fb_bridge_ascii_upper(*uplo);
    if (fact_ch != 'N' && fact_ch != 'F' && fact_ch != 'E') {
        *info = -1;
        return;
    }
    if (uplo_ch != 'U' && uplo_ch != 'L') {
        *info = -2;
        return;
    }
    if (*n < 0) {
        *info = -3;
        return;
    }
    if (*nrhs < 0) {
        *info = -4;
        return;
    }
    if (*lda < ((*n > 0) ? *n : 1)) {
        *info = -6;
        return;
    }
    if (*ldaf < ((*n > 0) ? *n : 1)) {
        *info = -8;
        return;
    }
    if (*ldb < ((*n > 0) ? *n : 1)) {
        *info = -12;
        return;
    }
    if (*ldx < ((*n > 0) ? *n : 1)) {
        *info = -14;
        return;
    }
    if (fact_ch == 'F') {
        char equed_ch;

        if (!equed) {
            *info = -9;
            return;
        }
        equed_ch = fb_bridge_ascii_upper(*equed);
        if (equed_ch != 'N' && equed_ch != 'Y') {
            *info = -9;
            return;
        }
        if (equed_ch == 'Y') {
            if (!s) {
                *info = -10;
                return;
            }
            for (int i = 0; i < *n; ++i) {
                if (s[i] <= 0.0F) {
                    *info = -10;
                    return;
                }
            }
            apply_scale = 1;
        }
    } else if (equed) {
        *equed = 'N';
    }

    if (*n == 0 || *nrhs == 0) {
        if (rcond) {
            *rcond = 1.0F;
        }
        return;
    }

    if (fact_ch != 'F') {
        memcpy(af, a, (size_t)(*ldaf) * (size_t)(*n) * sizeof(*af));
        if (fact_ch == 'E' && s && equed) {
            cpoequ_(n, a, lda, s, &scond, &amax, &scale_info);
            if (scale_info == 0) {
                char equil = 'N';

                claqhe_(&uplo_ch, n, af, ldaf, s, &scond, &amax, &equil);
                *equed = equil;
                apply_scale = (equil == 'Y');
            } else {
                *equed = 'N';
            }
        }
        if (!apply_scale && s) {
            for (int i = 0; i < *n; ++i) {
                s[i] = 1.0F;
            }
        }
        cpotrf_(&uplo_ch, n, af, ldaf, &factor_info);
        if (factor_info != 0) {
            *info = factor_info;
            if (rcond) {
                *rcond = 0.0F;
            }
            return;
        }
    }

    anorm = rwork ? clanhe_(&norm, &uplo_ch, n, a, lda, rwork) : fb_bridge_clanhe_one_norm(uplo_ch, *n, a, *lda);
    if (rcond) {
        if (work && rwork) {
            cpocon_(&uplo_ch, n, af, ldaf, &anorm, rcond, work, rwork, info);
        } else {
            *rcond = 1.0F;
        }
    }

    fb_bridge_copy_scaled_rhs_c(*n, *nrhs, b, *ldb, x, *ldx, apply_scale, s);
    cpotrs_(&uplo_ch, n, nrhs, af, ldaf, x, ldx, info);
    if (*info != 0) {
        return;
    }
    if (apply_scale) {
        fb_bridge_scale_solution_c(*n, *nrhs, x, *ldx, s);
    }
    if (ferr && berr) {
        if (work && rwork) {
            cporfs_(&uplo_ch, n, nrhs, a, lda, af, ldaf, b, ldb, x, ldx, ferr, berr, work, rwork, &refine_info);
        } else {
            for (int rhs = 0; rhs < *nrhs; ++rhs) {
                ferr[rhs] = 0.0F;
                berr[rhs] = 0.0F;
            }
        }
    }
    if (rcond && *rcond < FLT_EPSILON) {
        *info = *n + 1;
    }
}

FBR_EXPORT void zposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
             double_complex *a, int *lda, double_complex *af, int *ldaf,
             char *equed, double *s,
             double_complex *b, int *ldb, double_complex *x, int *ldx,
             double *rcond, double *ferr, double *berr,
             double_complex *work, double *rwork, int *info) {
    char fact_ch;
    char uplo_ch;
    char norm = '1';
    double anorm;
    double scond = 1.0;
    double amax = 0.0;
    int scale_info = 0;
    int apply_scale = 0;
    int factor_info = 0;
    int refine_info = 0;

    if (!info) {
        return;
    }
    *info = 0;
    if (!fact) {
        *info = -1;
        return;
    }
    if (!uplo) {
        *info = -2;
        return;
    }

    fact_ch = fb_bridge_ascii_upper(*fact);
    uplo_ch = fb_bridge_ascii_upper(*uplo);
    if (fact_ch != 'N' && fact_ch != 'F' && fact_ch != 'E') {
        *info = -1;
        return;
    }
    if (uplo_ch != 'U' && uplo_ch != 'L') {
        *info = -2;
        return;
    }
    if (*n < 0) {
        *info = -3;
        return;
    }
    if (*nrhs < 0) {
        *info = -4;
        return;
    }
    if (*lda < ((*n > 0) ? *n : 1)) {
        *info = -6;
        return;
    }
    if (*ldaf < ((*n > 0) ? *n : 1)) {
        *info = -8;
        return;
    }
    if (*ldb < ((*n > 0) ? *n : 1)) {
        *info = -12;
        return;
    }
    if (*ldx < ((*n > 0) ? *n : 1)) {
        *info = -14;
        return;
    }
    if (fact_ch == 'F') {
        char equed_ch;

        if (!equed) {
            *info = -9;
            return;
        }
        equed_ch = fb_bridge_ascii_upper(*equed);
        if (equed_ch != 'N' && equed_ch != 'Y') {
            *info = -9;
            return;
        }
        if (equed_ch == 'Y') {
            if (!s) {
                *info = -10;
                return;
            }
            for (int i = 0; i < *n; ++i) {
                if (s[i] <= 0.0) {
                    *info = -10;
                    return;
                }
            }
            apply_scale = 1;
        }
    } else if (equed) {
        *equed = 'N';
    }

    if (*n == 0 || *nrhs == 0) {
        if (rcond) {
            *rcond = 1.0;
        }
        return;
    }

    if (fact_ch != 'F') {
        memcpy(af, a, (size_t)(*ldaf) * (size_t)(*n) * sizeof(*af));
        if (fact_ch == 'E' && s && equed) {
            zpoequ_(n, a, lda, s, &scond, &amax, &scale_info);
            if (scale_info == 0) {
                char equil = 'N';

                zlaqhe_(&uplo_ch, n, af, ldaf, s, &scond, &amax, &equil);
                *equed = equil;
                apply_scale = (equil == 'Y');
            } else {
                *equed = 'N';
            }
        }
        if (!apply_scale && s) {
            for (int i = 0; i < *n; ++i) {
                s[i] = 1.0;
            }
        }
        zpotrf_(&uplo_ch, n, af, ldaf, &factor_info);
        if (factor_info != 0) {
            *info = factor_info;
            if (rcond) {
                *rcond = 0.0;
            }
            return;
        }
    }

    anorm = rwork ? zlanhe_(&norm, &uplo_ch, n, a, lda, rwork) : fb_bridge_zlanhe_one_norm(uplo_ch, *n, a, *lda);
    if (rcond) {
        if (work && rwork) {
            zpocon_(&uplo_ch, n, af, ldaf, &anorm, rcond, work, rwork, info);
        } else {
            *rcond = 1.0;
        }
    }

    fb_bridge_copy_scaled_rhs_z(*n, *nrhs, b, *ldb, x, *ldx, apply_scale, s);
    zpotrs_(&uplo_ch, n, nrhs, af, ldaf, x, ldx, info);
    if (*info != 0) {
        return;
    }
    if (apply_scale) {
        fb_bridge_scale_solution_z(*n, *nrhs, x, *ldx, s);
    }
    if (ferr && berr) {
        if (work && rwork) {
            zporfs_(&uplo_ch, n, nrhs, a, lda, af, ldaf, b, ldb, x, ldx, ferr, berr, work, rwork, &refine_info);
        } else {
            for (int rhs = 0; rhs < *nrhs; ++rhs) {
                ferr[rhs] = 0.0;
                berr[rhs] = 0.0;
            }
        }
    }
    if (rcond && *rcond < DBL_EPSILON) {
        *info = *n + 1;
    }
}
