#!/usr/bin/env python3
"""
Rewrites blas_fortran_bridge.c removing all functions that already have
Fortran-style (xyz_) primary implementations in dedicated source files.

KEEP in bridge (source files use _ref as primary):
  Real L1: saxpy, daxpy, scopy, dcopy, sscal, dscal, sswap, dswap, srot, drot
  Complex L1: caxpy, zaxpy, ccopy, zcopy, cscal, zscal, csscal, zdscal, cswap, zswap
  Real L2: sgemv, dgemv, sger, dger, ssymv, dsymv, strsv, dtrsv, strmv, dtrmv,
           ssyr, dsyr, ssyr2, dsyr2, sgbmv, dgbmv
  Complex L2 (refs-only source): cher, zher, cher2, zher2, cgbmv, zgbmv
  Real L3: sgemm, dgemm, strsm, dtrsm, strmm, dtrmm, ssymm, dsymm, ssyrk, dsyrk, ssyr2k, dsyr2k
  Complex L3 (refs-only source): cgemm, zgemm, chemm, zhemm, cherk, zherk, cher2k, zher2k,
                                  csymm, zsymm, csyrk, zsyrk, csyr2k, zsyr2k, ctrmm, ztrmm

REMOVE from bridge (source files define xyz_ directly):
  Real L1 with Fortran src: sdot, ddot, snrm2, dnrm2, sasum, dasum, isamax, idamax,
                             scnrm2, dznrm2, scasum, dzasum, icamax, izamax
  Complex L2 with Fortran src: cgemv, zgemv, cgeru, cgerc, zgeru, zgerc, chemv, zhemv,
                                ctrmv, ztrmv, ctrsv, ztrsv, csymv, zsymv, ctbsv, ztbsv
  Complex L3 with Fortran src: ctrsm, ztrsm
"""

new_content = r'''/**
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
 * NOTE: These functions are NOT marked FBR_EXPORT — they are internal to
 * the DLL. faster-blaster's conv_thunks.c handles Fortran<->CBLAS at runtime.
 */

#include <blas_reference.h>
#include <blas_complex.h>

/* ========================================================================
 * BLAS Level 1 – real precision (only those WITHOUT Fortran-style in source)
 * NOT included: sdot_, ddot_, snrm2_, dnrm2_, sasum_, dasum_,
 *               isamax_, idamax_, scnrm2_, dznrm2_, scasum_, dzasum_,
 *               icamax_, izamax_  (all defined in their own .c files)
 * ======================================================================== */

void saxpy_(const int *n, const float *a,
            const float *x, const int *incx, float *y, const int *incy)
    { cblas_saxpy(*n, *a, x, *incx, y, *incy); }

void daxpy_(const int *n, const double *a,
            const double *x, const int *incx, double *y, const int *incy)
    { cblas_daxpy(*n, *a, x, *incx, y, *incy); }

void scopy_(const int *n, const float *x, const int *incx,
            float *y, const int *incy)
    { cblas_scopy(*n, x, *incx, y, *incy); }

void dcopy_(const int *n, const double *x, const int *incx,
            double *y, const int *incy)
    { cblas_dcopy(*n, x, *incx, y, *incy); }

void sscal_(const int *n, const float *a, float *x, const int *incx)
    { cblas_sscal(*n, *a, x, *incx); }

void dscal_(const int *n, const double *a, double *x, const int *incx)
    { cblas_dscal(*n, *a, x, *incx); }

void sswap_(const int *n, float *x, const int *incx,
            float *y, const int *incy)
    { cblas_sswap(*n, x, *incx, y, *incy); }

void dswap_(const int *n, double *x, const int *incx,
            double *y, const int *incy)
    { cblas_dswap(*n, x, *incx, y, *incy); }

void srot_(const int *n, float *x, const int *incx,
           float *y, const int *incy, const float *c, const float *s)
    { cblas_srot(*n, x, *incx, y, *incy, *c, *s); }

void drot_(const int *n, double *x, const int *incx,
           double *y, const int *incy, const double *c, const double *s)
    { cblas_drot(*n, x, *incx, y, *incy, *c, *s); }

/* ========================================================================
 * BLAS Level 1 – complex precision (only those WITHOUT Fortran-style in source)
 * NOT included: scnrm2_, dznrm2_, scasum_, dzasum_, icamax_, izamax_
 *               (all defined in their own .c files)
 * ======================================================================== */

void caxpy_(const int *n, const float_complex *a,
            const float_complex *x, const int *incx,
            float_complex *y, const int *incy)
    { cblas_caxpy(*n, a, x, *incx, y, *incy); }

void zaxpy_(const int *n, const double_complex *a,
            const double_complex *x, const int *incx,
            double_complex *y, const int *incy)
    { cblas_zaxpy(*n, a, x, *incx, y, *incy); }

void ccopy_(const int *n, const float_complex *x, const int *incx,
            float_complex *y, const int *incy)
    { cblas_ccopy(*n, x, *incx, y, *incy); }

void zcopy_(const int *n, const double_complex *x, const int *incx,
            double_complex *y, const int *incy)
    { cblas_zcopy(*n, x, *incx, y, *incy); }

void cscal_(const int *n, const float_complex *a,
            float_complex *x, const int *incx)
    { cblas_cscal(*n, a, x, *incx); }

void zscal_(const int *n, const double_complex *a,
            double_complex *x, const int *incx)
    { cblas_zscal(*n, a, x, *incx); }

void csscal_(const int *n, const float *a,
             float_complex *x, const int *incx)
    { cblas_csscal(*n, *a, x, *incx); }

void zdscal_(const int *n, const double *a,
             double_complex *x, const int *incx)
    { cblas_zdscal(*n, *a, x, *incx); }

void cswap_(const int *n, float_complex *x, const int *incx,
            float_complex *y, const int *incy)
    { cblas_cswap(*n, x, *incx, y, *incy); }

void zswap_(const int *n, double_complex *x, const int *incx,
            double_complex *y, const int *incy)
    { cblas_zswap(*n, x, *incx, y, *incy); }

/* ========================================================================
 * BLAS Level 2 – real precision
 * (real source files use _ref as primary, so bridge provides Fortran wrappers)
 * NOTE: non-const pointers for sgemv_/dgemv_/sger_/dger_ to match
 *       forward declarations in lapack_forward_decls.h
 * ======================================================================== */

void sgemv_(char *trans, int *m, int *n,
            float *alpha, float *a, int *lda,
            float *x, int *incx, float *beta,
            float *y, int *incy)
    { cblas_sgemv(*trans, *m, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy); }

void dgemv_(char *trans, int *m, int *n,
            double *alpha, double *a, int *lda,
            double *x, int *incx, double *beta,
            double *y, int *incy)
    { cblas_dgemv(*trans, *m, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy); }

void sger_(int *m, int *n, float *alpha,
           float *x, int *incx, float *y, int *incy,
           float *a, int *lda)
    { cblas_sger(*m, *n, *alpha, x, *incx, y, *incy, a, *lda); }

void dger_(int *m, int *n, double *alpha,
           double *x, int *incx, double *y, int *incy,
           double *a, int *lda)
    { cblas_dger(*m, *n, *alpha, x, *incx, y, *incy, a, *lda); }

void ssymv_(const char *uplo, const int *n, const float *alpha,
            const float *a, const int *lda, const float *x, const int *incx,
            const float *beta, float *y, const int *incy)
    { cblas_ssymv(*uplo, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy); }

void dsymv_(const char *uplo, const int *n, const double *alpha,
            const double *a, const int *lda, const double *x, const int *incx,
            const double *beta, double *y, const int *incy)
    { cblas_dsymv(*uplo, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy); }

void strsv_(const char *uplo, const char *trans, const char *diag,
            const int *n, const float *a, const int *lda,
            float *x, const int *incx)
    { cblas_strsv(*uplo, *trans, *diag, *n, a, *lda, x, *incx); }

void dtrsv_(const char *uplo, const char *trans, const char *diag,
            const int *n, const double *a, const int *lda,
            double *x, const int *incx)
    { cblas_dtrsv(*uplo, *trans, *diag, *n, a, *lda, x, *incx); }

void strmv_(const char *uplo, const char *trans, const char *diag,
            const int *n, const float *a, const int *lda,
            float *x, const int *incx)
    { cblas_strmv(*uplo, *trans, *diag, *n, a, *lda, x, *incx); }

void dtrmv_(const char *uplo, const char *trans, const char *diag,
            const int *n, const double *a, const int *lda,
            double *x, const int *incx)
    { cblas_dtrmv(*uplo, *trans, *diag, *n, a, *lda, x, *incx); }

void ssyr_(const char *uplo, const int *n, const float *alpha,
           const float *x, const int *incx, float *a, const int *lda)
    { cblas_ssyr(*uplo, *n, *alpha, x, *incx, a, *lda); }

void dsyr_(const char *uplo, const int *n, const double *alpha,
           const double *x, const int *incx, double *a, const int *lda)
    { cblas_dsyr(*uplo, *n, *alpha, x, *incx, a, *lda); }

void ssyr2_(const char *uplo, const int *n, const float *alpha,
            const float *x, const int *incx,
            const float *y, const int *incy, float *a, const int *lda)
    { ssyr2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, a, *lda); }

void dsyr2_(const char *uplo, const int *n, const double *alpha,
            const double *x, const int *incx,
            const double *y, const int *incy, double *a, const int *lda)
    { dsyr2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, a, *lda); }

void sgbmv_(const char *trans, const int *m, const int *n,
            const int *kl, const int *ku, const float *alpha,
            const float *a, const int *lda, const float *x, const int *incx,
            const float *beta, float *y, const int *incy)
    { cblas_sgbmv(*trans, *m, *n, *kl, *ku, *alpha, a, *lda, x, *incx, *beta, y, *incy); }

void dgbmv_(const char *trans, const int *m, const int *n,
            const int *kl, const int *ku, const double *alpha,
            const double *a, const int *lda, const double *x, const int *incx,
            const double *beta, double *y, const int *incy)
    { cblas_dgbmv(*trans, *m, *n, *kl, *ku, *alpha, a, *lda, x, *incx, *beta, y, *incy); }

void stbsv_(const char *uplo, const char *trans, const char *diag,
            const int *n, const int *k, const float *a, const int *lda,
            float *x, const int *incx)
    { stbsv_ref(*uplo, *trans, *diag, *n, *k, a, *lda, x, *incx); }

void dtbsv_(const char *uplo, const char *trans, const char *diag,
            const int *n, const int *k, const double *a, const int *lda,
            double *x, const int *incx)
    { dtbsv_ref(*uplo, *trans, *diag, *n, *k, a, *lda, x, *incx); }

/* ========================================================================
 * BLAS Level 2 – complex precision, refs-only sources
 * NOT included: cgemv_, zgemv_, cgeru_, cgerc_, zgeru_, zgerc_, chemv_,
 *   zhemv_, ctrmv_, ztrmv_, ctrsv_, ztrsv_, csymv_, zsymv_, ctbsv_, ztbsv_
 *   (all defined in their own dedicated .c files with Fortran-style primary)
 * ======================================================================== */

void cher_(const char *uplo, const int *n, const float *alpha,
           const float_complex *x, const int *incx,
           float_complex *a, const int *lda)
    { cblas_cher(*uplo, *n, *alpha, x, *incx, a, *lda); }

void zher_(const char *uplo, const int *n, const double *alpha,
           const double_complex *x, const int *incx,
           double_complex *a, const int *lda)
    { cblas_zher(*uplo, *n, *alpha, x, *incx, a, *lda); }

void cher2_(const char *uplo, const int *n, const float_complex *alpha,
            const float_complex *x, const int *incx,
            const float_complex *y, const int *incy,
            float_complex *a, const int *lda)
    { cher2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, a, *lda); }

void zher2_(const char *uplo, const int *n, const double_complex *alpha,
            const double_complex *x, const int *incx,
            const double_complex *y, const int *incy,
            double_complex *a, const int *lda)
    { zher2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, a, *lda); }

void cgbmv_(const char *trans, const int *m, const int *n,
            const int *kl, const int *ku, const float_complex *alpha,
            const float_complex *a, const int *lda,
            const float_complex *x, const int *incx,
            const float_complex *beta, float_complex *y, const int *incy)
    { cblas_cgbmv(*trans, *m, *n, *kl, *ku, *alpha, a, *lda, x, *incx, *beta, y, *incy); }

void zgbmv_(const char *trans, const int *m, const int *n,
            const int *kl, const int *ku, const double_complex *alpha,
            const double_complex *a, const int *lda,
            const double_complex *x, const int *incx,
            const double_complex *beta, double_complex *y, const int *incy)
    { cblas_zgbmv(*trans, *m, *n, *kl, *ku, *alpha, a, *lda, x, *incx, *beta, y, *incy); }

/* ========================================================================
 * BLAS Level 3 – real precision
 * (real source files use _ref as primary, bridge provides Fortran wrappers)
 * ======================================================================== */

void sgemm_(const char *ta, const char *tb,
            const int *m, const int *n, const int *k,
            const float *alpha, const float *a, const int *lda,
            const float *b, const int *ldb,
            const float *beta, float *c, const int *ldc)
    { cblas_sgemm(*ta, *tb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

void dgemm_(const char *ta, const char *tb,
            const int *m, const int *n, const int *k,
            const double *alpha, const double *a, const int *lda,
            const double *b, const int *ldb,
            const double *beta, double *c, const int *ldc)
    { cblas_dgemm(*ta, *tb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

void strsm_(const char *side, const char *uplo, const char *trans, const char *diag,
            const int *m, const int *n, const float *alpha,
            const float *a, const int *lda, float *b, const int *ldb)
    { cblas_strsm(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb); }

void dtrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
            const int *m, const int *n, const double *alpha,
            const double *a, const int *lda, double *b, const int *ldb)
    { cblas_dtrsm(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb); }

void strmm_(const char *side, const char *uplo, const char *trans, const char *diag,
            const int *m, const int *n, const float *alpha,
            const float *a, const int *lda, float *b, const int *ldb)
    { cblas_strmm(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb); }

void dtrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
            const int *m, const int *n, const double *alpha,
            const double *a, const int *lda, double *b, const int *ldb)
    { cblas_dtrmm(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb); }

void ssymm_(const char *side, const char *uplo, const int *m, const int *n,
            const float *alpha, const float *a, const int *lda,
            const float *b, const int *ldb, const float *beta,
            float *c, const int *ldc)
    { cblas_ssymm(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

void dsymm_(const char *side, const char *uplo, const int *m, const int *n,
            const double *alpha, const double *a, const int *lda,
            const double *b, const int *ldb, const double *beta,
            double *c, const int *ldc)
    { cblas_dsymm(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

void ssyrk_(const char *uplo, const char *trans, const int *n, const int *k,
            const float *alpha, const float *a, const int *lda,
            const float *beta, float *c, const int *ldc)
    { cblas_ssyrk(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc); }

void dsyrk_(const char *uplo, const char *trans, const int *n, const int *k,
            const double *alpha, const double *a, const int *lda,
            const double *beta, double *c, const int *ldc)
    { cblas_dsyrk(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc); }

void ssyr2k_(const char *uplo, const char *trans, const int *n, const int *k,
             const float *alpha, const float *a, const int *lda,
             const float *b, const int *ldb,
             const float *beta, float *c, const int *ldc)
    { cblas_ssyr2k(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

void dsyr2k_(const char *uplo, const char *trans, const int *n, const int *k,
             const double *alpha, const double *a, const int *lda,
             const double *b, const int *ldb,
             const double *beta, double *c, const int *ldc)
    { cblas_dsyr2k(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

/* ========================================================================
 * BLAS Level 3 – complex precision, refs-only sources
 * NOT included: ctrsm_, ztrsm_  (defined in ctrsm.c, ztrsm.c with Fortran-style primary)
 * ======================================================================== */

void cgemm_(const char *ta, const char *tb,
            const int *m, const int *n, const int *k,
            const float_complex *alpha, const float_complex *a, const int *lda,
            const float_complex *b, const int *ldb,
            const float_complex *beta, float_complex *c, const int *ldc)
    { cblas_cgemm(*ta, *tb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

void zgemm_(const char *ta, const char *tb,
            const int *m, const int *n, const int *k,
            const double_complex *alpha, const double_complex *a, const int *lda,
            const double_complex *b, const int *ldb,
            const double_complex *beta, double_complex *c, const int *ldc)
    { cblas_zgemm(*ta, *tb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

void ctrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
            const int *m, const int *n, const float_complex *alpha,
            const float_complex *a, const int *lda, float_complex *b, const int *ldb)
    { cblas_ctrmm(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb); }

void ztrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
            const int *m, const int *n, const double_complex *alpha,
            const double_complex *a, const int *lda, double_complex *b, const int *ldb)
    { cblas_ztrmm(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb); }

void csymm_(const char *side, const char *uplo, const int *m, const int *n,
            const float_complex *alpha, const float_complex *a, const int *lda,
            const float_complex *b, const int *ldb, const float_complex *beta,
            float_complex *c, const int *ldc)
    { cblas_csymm(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

void zsymm_(const char *side, const char *uplo, const int *m, const int *n,
            const double_complex *alpha, const double_complex *a, const int *lda,
            const double_complex *b, const int *ldb, const double_complex *beta,
            double_complex *c, const int *ldc)
    { cblas_zsymm(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

void chemm_(const char *side, const char *uplo, const int *m, const int *n,
            const float_complex *alpha, const float_complex *a, const int *lda,
            const float_complex *b, const int *ldb, const float_complex *beta,
            float_complex *c, const int *ldc)
    { cblas_chemm(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

void zhemm_(const char *side, const char *uplo, const int *m, const int *n,
            const double_complex *alpha, const double_complex *a, const int *lda,
            const double_complex *b, const int *ldb, const double_complex *beta,
            double_complex *c, const int *ldc)
    { cblas_zhemm(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

void csyrk_(const char *uplo, const char *trans, const int *n, const int *k,
            const float_complex *alpha, const float_complex *a, const int *lda,
            const float_complex *beta, float_complex *c, const int *ldc)
    { cblas_csyrk(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc); }

void zsyrk_(const char *uplo, const char *trans, const int *n, const int *k,
            const double_complex *alpha, const double_complex *a, const int *lda,
            const double_complex *beta, double_complex *c, const int *ldc)
    { cblas_zsyrk(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc); }

void cherk_(const char *uplo, const char *trans, const int *n, const int *k,
            const float *alpha, const float_complex *a, const int *lda,
            const float *beta, float_complex *c, const int *ldc)
    { cblas_cherk(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc); }

void zherk_(const char *uplo, const char *trans, const int *n, const int *k,
            const double *alpha, const double_complex *a, const int *lda,
            const double *beta, double_complex *c, const int *ldc)
    { cblas_zherk(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc); }

void csyr2k_(const char *uplo, const char *trans, const int *n, const int *k,
             const float_complex *alpha, const float_complex *a, const int *lda,
             const float_complex *b, const int *ldb,
             const float_complex *beta, float_complex *c, const int *ldc)
    { cblas_csyr2k(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

void zsyr2k_(const char *uplo, const char *trans, const int *n, const int *k,
             const double_complex *alpha, const double_complex *a, const int *lda,
             const double_complex *b, const int *ldb,
             const double_complex *beta, double_complex *c, const int *ldc)
    { cblas_zsyr2k(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

void cher2k_(const char *uplo, const char *trans, const int *n, const int *k,
             const float_complex *alpha, const float_complex *a, const int *lda,
             const float_complex *b, const int *ldb,
             const float *beta, float_complex *c, const int *ldc)
    { cblas_cher2k(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }

void zher2k_(const char *uplo, const char *trans, const int *n, const int *k,
             const double_complex *alpha, const double_complex *a, const int *lda,
             const double_complex *b, const int *ldb,
             const double *beta, double_complex *c, const int *ldc)
    { cblas_zher2k(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc); }
'''

out_path = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\utils\blas_fortran_bridge.c'
with open(out_path, 'w', newline='\n') as f:
    f.write(new_content)
print(f"Written: {out_path}")
print(f"Lines: {new_content.count(chr(10))}")
