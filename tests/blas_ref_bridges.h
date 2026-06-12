/**
 * @file blas_ref_bridges.h
 * @brief Static inline bridge functions mapping _ref-style calls to cblas_* API
 *
 * The test files were written against internal _ref functions which are not
 * exported from the shared library. These bridges convert:
 *   - char trans/uplo/side/diag  →  int CBLAS enum constants
 *   - Implicit column-major order → explicit CblasColMajor (102)
 * so that existing test call sites compile and link without modification.
 *
 * Do NOT use in production code. Test infrastructure only.
 */

#pragma once

#include "blas_l1_reference.h"
#include "blas_l2_reference.h"
#include "blas_l3_reference.h"
#include <blas_complex.h>

/* ---- Enum constant helpers ------------------------------------------ */

/* Convert char trans ('N','T','C') → CBLAS int */
static inline int _blas_trans(char c) {
    return (c == 'T' || c == 't') ? 112 : (c == 'C' || c == 'c') ? 113 : 111;
}
/* Convert char uplo ('U','L') → CBLAS int */
static inline int _blas_uplo(char c) {
    return (c == 'L' || c == 'l') ? 122 : 121;
}
/* Convert char side ('L','R') → CBLAS int */
static inline int _blas_side(char c) {
    return (c == 'R' || c == 'r') ? 142 : 141;
}
/* Convert char diag ('N','U') → CBLAS int */
static inline int _blas_diag(char c) {
    return (c == 'U' || c == 'u') ? 132 : 131;
}

#define COL_MAJ 102   /* CblasColMajor */

/* ====================================================================
   BLAS Level 1 bridges
   ==================================================================== */

/* ---------- AXPY ---------------------------------------------------- */
static inline void saxpy_ref(int n, float alpha, const float *x, int incx, float *y, int incy) {
    cblas_saxpy(n, alpha, x, incx, y, incy);
}
static inline void daxpy_ref(int n, double alpha, const double *x, int incx, double *y, int incy) {
    cblas_daxpy(n, alpha, x, incx, y, incy);
}
static inline void caxpy_ref(int n, float_complex alpha, const float_complex *x, int incx, float_complex *y, int incy) {
    cblas_caxpy(n, &alpha, x, incx, y, incy);
}
static inline void zaxpy_ref(int n, double_complex alpha, const double_complex *x, int incx, double_complex *y,
                             int incy) {
    cblas_zaxpy(n, &alpha, x, incx, y, incy);
}

/* ---------- DOT ----------------------------------------------------- */
static inline float sdot_ref(int n, const float *x, int incx, const float *y, int incy) {
    return cblas_sdot(n, x, incx, y, incy);
}
static inline double ddot_ref(int n, const double *x, int incx, const double *y, int incy) {
    return cblas_ddot(n, x, incx, y, incy);
}
static inline float_complex cdotc_ref(int n, const float_complex *x, int incx, const float_complex *y, int incy) {
    float_complex result = csetf(0.0F, 0.0F);
    cblas_cdotc(&result, n, x, incx, y, incy);
    return result;
}
static inline double_complex zdotc_ref(int n, const double_complex *x, int incx, const double_complex *y, int incy) {
    double_complex result = cset(0.0, 0.0);
    cblas_zdotc(&result, n, x, incx, y, incy);
    return result;
}

/* ---------- SCAL ---------------------------------------------------- */
static inline void sscal_ref(int n, float alpha, float *x, int incx) {
    cblas_sscal(n, alpha, x, incx);
}
static inline void dscal_ref(int n, double alpha, double *x, int incx) {
    cblas_dscal(n, alpha, x, incx);
}
static inline void cscal_ref(int n, float_complex alpha, float_complex *x, int incx) {
    cblas_cscal(n, &alpha, x, incx);
}
static inline void zscal_ref(int n, double_complex alpha, double_complex *x, int incx) {
    cblas_zscal(n, &alpha, x, incx);
}

/* ====================================================================
   BLAS Level 2 bridges
   ==================================================================== */

/* ---------- GEMV ---------------------------------------------------- */
static inline void sgemv_ref(char t, int m, int n, float a, const float *A, int lda,
    const float *x, int incx, float b, float *y, int incy) {
    cblas_sgemv(COL_MAJ, _blas_trans(t), m, n, a, A, lda, x, incx, b, y, incy);
}
static inline void dgemv_ref(char t, int m, int n, double a, const double *A, int lda,
    const double *x, int incx, double b, double *y, int incy) {
    cblas_dgemv(COL_MAJ, _blas_trans(t), m, n, a, A, lda, x, incx, b, y, incy);
}
static inline void cgemv_ref(char t, int m, int n, float_complex a, const float_complex *A,
    int lda, const float_complex *x, int incx, float_complex b, float_complex *y, int incy) {
    cblas_cgemv(COL_MAJ, _blas_trans(t), m, n, a, A, lda, x, incx, b, y, incy);
}
static inline void zgemv_ref(char t, int m, int n, double_complex a, const double_complex *A,
    int lda, const double_complex *x, int incx, double_complex b, double_complex *y, int incy) {
    cblas_zgemv(COL_MAJ, _blas_trans(t), m, n, a, A, lda, x, incx, b, y, incy);
}

/* ---------- GBMV ---------------------------------------------------- */
static inline void sgbmv_ref(char t, int m, int n, int kl, int ku, float a,
    const float *A, int lda, const float *x, int incx, float b, float *y, int incy) {
    cblas_sgbmv(COL_MAJ, _blas_trans(t), m, n, kl, ku, a, A, lda, x, incx, b, y, incy);
}
static inline void dgbmv_ref(char t, int m, int n, int kl, int ku, double a,
    const double *A, int lda, const double *x, int incx, double b, double *y, int incy) {
    cblas_dgbmv(COL_MAJ, _blas_trans(t), m, n, kl, ku, a, A, lda, x, incx, b, y, incy);
}
static inline void cgbmv_ref(char t, int m, int n, int kl, int ku, float_complex a,
    const float_complex *A, int lda, const float_complex *x, int incx,
    float_complex b, float_complex *y, int incy) {
    cblas_cgbmv(COL_MAJ, _blas_trans(t), m, n, kl, ku, a, A, lda, x, incx, b, y, incy);
}
static inline void zgbmv_ref(char t, int m, int n, int kl, int ku, double_complex a,
    const double_complex *A, int lda, const double_complex *x, int incx,
    double_complex b, double_complex *y, int incy) {
    cblas_zgbmv(COL_MAJ, _blas_trans(t), m, n, kl, ku, a, A, lda, x, incx, b, y, incy);
}

/* ---------- SYMV / HEMV --------------------------------------------- */
static inline void ssymv_ref(char u, int n, float a, const float *A, int lda,
    const float *x, int incx, float b, float *y, int incy) {
    cblas_ssymv(COL_MAJ, _blas_uplo(u), n, a, A, lda, x, incx, b, y, incy);
}
static inline void dsymv_ref(char u, int n, double a, const double *A, int lda,
    const double *x, int incx, double b, double *y, int incy) {
    cblas_dsymv(COL_MAJ, _blas_uplo(u), n, a, A, lda, x, incx, b, y, incy);
}
static inline void chemv_ref(char u, int n, float_complex a, const float_complex *A, int lda,
    const float_complex *x, int incx, float_complex b, float_complex *y, int incy) {
    cblas_chemv(COL_MAJ, _blas_uplo(u), n, a, A, lda, x, incx, b, y, incy);
}
static inline void zhemv_ref(char u, int n, double_complex a, const double_complex *A, int lda,
    const double_complex *x, int incx, double_complex b, double_complex *y, int incy) {
    cblas_zhemv(COL_MAJ, _blas_uplo(u), n, a, A, lda, x, incx, b, y, incy);
}

/* ---------- GER (rank-1 updates) ------------------------------------ */
static inline void sger_ref(int m, int n, float a, const float *x, int incx,
    const float *y, int incy, float *A, int lda) {
    cblas_sger(COL_MAJ, m, n, a, x, incx, y, incy, A, lda);
}
static inline void dger_ref(int m, int n, double a, const double *x, int incx,
    const double *y, int incy, double *A, int lda) {
    cblas_dger(COL_MAJ, m, n, a, x, incx, y, incy, A, lda);
}
static inline void cgeru_ref(int m, int n, float_complex a, const float_complex *x, int incx,
    const float_complex *y, int incy, float_complex *A, int lda) {
    cblas_cgeru(COL_MAJ, m, n, a, x, incx, y, incy, A, lda);
}
static inline void cgerc_ref(int m, int n, float_complex a, const float_complex *x, int incx,
    const float_complex *y, int incy, float_complex *A, int lda) {
    cblas_cgerc(COL_MAJ, m, n, a, x, incx, y, incy, A, lda);
}
static inline void zgeru_ref(int m, int n, double_complex a, const double_complex *x, int incx,
    const double_complex *y, int incy, double_complex *A, int lda) {
    cblas_zgeru(COL_MAJ, m, n, a, x, incx, y, incy, A, lda);
}
static inline void zgerc_ref(int m, int n, double_complex a, const double_complex *x, int incx,
    const double_complex *y, int incy, double_complex *A, int lda) {
    cblas_zgerc(COL_MAJ, m, n, a, x, incx, y, incy, A, lda);
}

/* ---------- SYR / HER (Symmetric/Hermitian rank-1 updates) ---------- */
static inline void ssyr_ref(char u, int n, float a, const float *x, int incx, float *A, int lda) {
    cblas_ssyr(COL_MAJ, _blas_uplo(u), n, a, x, incx, A, lda);
}
static inline void dsyr_ref(char u, int n, double a, const double *x, int incx, double *A, int lda) {
    cblas_dsyr(COL_MAJ, _blas_uplo(u), n, a, x, incx, A, lda);
}
static inline void cher_ref(char u, int n, float a, const float_complex *x, int incx, float_complex *A, int lda) {
    cblas_cher(COL_MAJ, _blas_uplo(u), n, a, x, incx, A, lda);
}
static inline void zher_ref(char u, int n, double a, const double_complex *x, int incx, double_complex *A, int lda) {
    cblas_zher(COL_MAJ, _blas_uplo(u), n, a, x, incx, A, lda);
}
static inline void csyr_ref(char u, int n, float_complex a, const float_complex *x, int incx, float_complex *A, int lda) {
    cblas_csyr(COL_MAJ, _blas_uplo(u), n, a, x, incx, A, lda);
}
static inline void zsyr_ref(char u, int n, double_complex a, const double_complex *x, int incx, double_complex *A, int lda) {
    cblas_zsyr(COL_MAJ, _blas_uplo(u), n, a, x, incx, A, lda);
}

/* ---------- SYR2 / HER2 (rank-2 updates) ---------------------------- */
static inline void ssyr2_ref(char u, int n, float a, const float *x, int incx,
    const float *y, int incy, float *A, int lda) {
    cblas_ssyr2(COL_MAJ, _blas_uplo(u), n, a, x, incx, y, incy, A, lda);
}
static inline void dsyr2_ref(char u, int n, double a, const double *x, int incx,
    const double *y, int incy, double *A, int lda) {
    cblas_dsyr2(COL_MAJ, _blas_uplo(u), n, a, x, incx, y, incy, A, lda);
}
static inline void csyr2_ref(char u, int n, float_complex a, const float_complex *x, int incx,
    const float_complex *y, int incy, float_complex *A, int lda) {
    cblas_csyr2(COL_MAJ, _blas_uplo(u), n, a, x, incx, y, incy, A, lda);
}
static inline void zsyr2_ref(char u, int n, double_complex a, const double_complex *x, int incx,
    const double_complex *y, int incy, double_complex *A, int lda) {
    cblas_zsyr2(COL_MAJ, _blas_uplo(u), n, a, x, incx, y, incy, A, lda);
}
static inline void cher2_ref(char u, int n, float_complex a, const float_complex *x, int incx,
    const float_complex *y, int incy, float_complex *A, int lda) {
    cblas_cher2(COL_MAJ, _blas_uplo(u), n, a, x, incx, y, incy, A, lda);
}
static inline void zher2_ref(char u, int n, double_complex a, const double_complex *x, int incx,
    const double_complex *y, int incy, double_complex *A, int lda) {
    cblas_zher2(COL_MAJ, _blas_uplo(u), n, a, x, incx, y, incy, A, lda);
}

/* ---------- TRMV / TRSV --------------------------------------------- */
static inline void strmv_ref(char u, char t, char d, int n, const float *A, int lda, float *x, int incx) {
    cblas_strmv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, A, lda, x, incx);
}
static inline void dtrmv_ref(char u, char t, char d, int n, const double *A, int lda, double *x, int incx) {
    cblas_dtrmv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, A, lda, x, incx);
}
static inline void ctrmv_ref(char u, char t, char d, int n, const float_complex *A, int lda, float_complex *x, int incx) {
    cblas_ctrmv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, A, lda, x, incx);
}
static inline void ztrmv_ref(char u, char t, char d, int n, const double_complex *A, int lda, double_complex *x, int incx) {
    cblas_ztrmv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, A, lda, x, incx);
}
static inline void strsv_ref(char u, char t, char d, int n, const float *A, int lda, float *x, int incx) {
    cblas_strsv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, A, lda, x, incx);
}
static inline void dtrsv_ref(char u, char t, char d, int n, const double *A, int lda, double *x, int incx) {
    cblas_dtrsv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, A, lda, x, incx);
}
static inline void ctrsv_ref(char u, char t, char d, int n, const float_complex *A, int lda, float_complex *x, int incx) {
    cblas_ctrsv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, A, lda, x, incx);
}
static inline void ztrsv_ref(char u, char t, char d, int n, const double_complex *A, int lda, double_complex *x, int incx) {
    cblas_ztrsv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, A, lda, x, incx);
}

/* ---------- TBMV / TBSV (triangular banded) ------------------------- */
static inline void stbmv_ref(char u, char t, char d, int n, int k, const float *A, int lda, float *x, int incx) {
    cblas_stbmv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, k, A, lda, x, incx);
}
static inline void dtbmv_ref(char u, char t, char d, int n, int k, const double *A, int lda, double *x, int incx) {
    cblas_dtbmv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, k, A, lda, x, incx);
}
static inline void ctbmv_ref(char u, char t, char d, int n, int k, const float_complex *A, int lda, float_complex *x, int incx) {
    cblas_ctbmv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, k, A, lda, x, incx);
}
static inline void ztbmv_ref(char u, char t, char d, int n, int k, const double_complex *A, int lda, double_complex *x, int incx) {
    cblas_ztbmv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, k, A, lda, x, incx);
}
static inline void stbsv_ref(char u, char t, char d, int n, int k, const float *A, int lda, float *x, int incx) {
    cblas_stbsv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, k, A, lda, x, incx);
}
static inline void dtbsv_ref(char u, char t, char d, int n, int k, const double *A, int lda, double *x, int incx) {
    cblas_dtbsv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, k, A, lda, x, incx);
}
static inline void ctbsv_ref(char u, char t, char d, int n, int k, const float_complex *A, int lda, float_complex *x, int incx) {
    cblas_ctbsv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, k, A, lda, x, incx);
}
static inline void ztbsv_ref(char u, char t, char d, int n, int k, const double_complex *A, int lda, double_complex *x, int incx) {
    cblas_ztbsv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, k, A, lda, x, incx);
}

/* ---------- TPMV / TPSV (triangular packed) ------------------------- */
static inline void stpmv_ref(char u, char t, char d, int n, const float *AP, float *x, int incx) {
    cblas_stpmv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, AP, x, incx);
}
static inline void dtpmv_ref(char u, char t, char d, int n, const double *AP, double *x, int incx) {
    cblas_dtpmv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, AP, x, incx);
}
static inline void ctpmv_ref(char u, char t, char d, int n, const float_complex *AP, float_complex *x, int incx) {
    cblas_ctpmv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, AP, x, incx);
}
static inline void ztpmv_ref(char u, char t, char d, int n, const double_complex *AP, double_complex *x, int incx) {
    cblas_ztpmv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, AP, x, incx);
}
static inline void stpsv_ref(char u, char t, char d, int n, const float *AP, float *x, int incx) {
    cblas_stpsv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, AP, x, incx);
}
static inline void dtpsv_ref(char u, char t, char d, int n, const double *AP, double *x, int incx) {
    cblas_dtpsv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, AP, x, incx);
}
static inline void ctpsv_ref(char u, char t, char d, int n, const float_complex *AP, float_complex *x, int incx) {
    cblas_ctpsv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, AP, x, incx);
}
static inline void ztpsv_ref(char u, char t, char d, int n, const double_complex *AP, double_complex *x, int incx) {
    cblas_ztpsv(COL_MAJ, _blas_uplo(u), _blas_trans(t), _blas_diag(d), n, AP, x, incx);
}

/* ---------- SBMV / HBMV / SPMV / HPMV / SPR / HPR / SPR2 / HPR2 --- */
/* These are declared in externs in the test but only tested via ASSERT_TRUE(1,...) */
/* Provide stubs so the translation units compile if someone references them */

/* ====================================================================
   BLAS Level 3 bridges
   ==================================================================== */

/* ---------- GEMM ---------------------------------------------------- */
static inline void cgemm_ref(char ta, char tb, int m, int n, int k, float_complex al,
    const float_complex *a, int lda, const float_complex *b, int ldb,
    float_complex be, float_complex *c, int ldc) {
    cblas_cgemm(COL_MAJ, _blas_trans(ta), _blas_trans(tb), m, n, k, al, a, lda, b, ldb, be, c, ldc);
}
static inline void zgemm_ref(char ta, char tb, int m, int n, int k, double_complex al,
    const double_complex *a, int lda, const double_complex *b, int ldb,
    double_complex be, double_complex *c, int ldc) {
    cblas_zgemm(COL_MAJ, _blas_trans(ta), _blas_trans(tb), m, n, k, al, a, lda, b, ldb, be, c, ldc);
}

/* ---------- HEMM ---------------------------------------------------- */
static inline void chemm_ref(char side, char uplo, int m, int n, float_complex al,
    const float_complex *a, int lda, const float_complex *b, int ldb,
    float_complex be, float_complex *c, int ldc) {
    cblas_chemm(COL_MAJ, _blas_side(side), _blas_uplo(uplo), m, n, al, a, lda, b, ldb, be, c, ldc);
}
static inline void zhemm_ref(char side, char uplo, int m, int n, double_complex al,
    const double_complex *a, int lda, const double_complex *b, int ldb,
    double_complex be, double_complex *c, int ldc) {
    cblas_zhemm(COL_MAJ, _blas_side(side), _blas_uplo(uplo), m, n, al, a, lda, b, ldb, be, c, ldc);
}

/* ---------- HERK ---------------------------------------------------- */
static inline void cherk_ref(char uplo, char trans, int n, int k, float al,
    const float_complex *a, int lda, float be, float_complex *c, int ldc) {
    cblas_cherk(COL_MAJ, _blas_uplo(uplo), _blas_trans(trans), n, k, al, a, lda, be, c, ldc);
}
static inline void zherk_ref(char uplo, char trans, int n, int k, double al,
    const double_complex *a, int lda, double be, double_complex *c, int ldc) {
    cblas_zherk(COL_MAJ, _blas_uplo(uplo), _blas_trans(trans), n, k, al, a, lda, be, c, ldc);
}

/* ---------- HER2K --------------------------------------------------- */
static inline void cher2k_ref(char uplo, char trans, int n, int k, float_complex al,
    const float_complex *a, int lda, const float_complex *b, int ldb,
    float be, float_complex *c, int ldc) {
    cblas_cher2k(COL_MAJ, _blas_uplo(uplo), _blas_trans(trans), n, k, al, a, lda, b, ldb, be, c, ldc);
}
static inline void zher2k_ref(char uplo, char trans, int n, int k, double_complex al,
    const double_complex *a, int lda, const double_complex *b, int ldb,
    double be, double_complex *c, int ldc) {
    cblas_zher2k(COL_MAJ, _blas_uplo(uplo), _blas_trans(trans), n, k, al, a, lda, b, ldb, be, c, ldc);
}

/* ---------- SYMM ---------------------------------------------------- */
static inline void csymm_ref(char side, char uplo, int m, int n, float_complex al,
    const float_complex *a, int lda, const float_complex *b, int ldb,
    float_complex be, float_complex *c, int ldc) {
    cblas_csymm(COL_MAJ, _blas_side(side), _blas_uplo(uplo), m, n, al, a, lda, b, ldb, be, c, ldc);
}
static inline void zsymm_ref(char side, char uplo, int m, int n, double_complex al,
    const double_complex *a, int lda, const double_complex *b, int ldb,
    double_complex be, double_complex *c, int ldc) {
    cblas_zsymm(COL_MAJ, _blas_side(side), _blas_uplo(uplo), m, n, al, a, lda, b, ldb, be, c, ldc);
}

/* ---------- SYRK ---------------------------------------------------- */
static inline void csyrk_ref(char uplo, char trans, int n, int k, float_complex al,
    const float_complex *a, int lda, float_complex be, float_complex *c, int ldc) {
    cblas_csyrk(COL_MAJ, _blas_uplo(uplo), _blas_trans(trans), n, k, al, a, lda, be, c, ldc);
}
static inline void zsyrk_ref(char uplo, char trans, int n, int k, double_complex al,
    const double_complex *a, int lda, double_complex be, double_complex *c, int ldc) {
    cblas_zsyrk(COL_MAJ, _blas_uplo(uplo), _blas_trans(trans), n, k, al, a, lda, be, c, ldc);
}

/* ---------- SYR2K --------------------------------------------------- */
static inline void csyr2k_ref(char uplo, char trans, int n, int k, float_complex al,
    const float_complex *a, int lda, const float_complex *b, int ldb,
    float_complex be, float_complex *c, int ldc) {
    cblas_csyr2k(COL_MAJ, _blas_uplo(uplo), _blas_trans(trans), n, k, al, a, lda, b, ldb, be, c, ldc);
}
static inline void zsyr2k_ref(char uplo, char trans, int n, int k, double_complex al,
    const double_complex *a, int lda, const double_complex *b, int ldb,
    double_complex be, double_complex *c, int ldc) {
    cblas_zsyr2k(COL_MAJ, _blas_uplo(uplo), _blas_trans(trans), n, k, al, a, lda, b, ldb, be, c, ldc);
}

/* ---------- TRMM ---------------------------------------------------- */
static inline void ctrmm_ref(char side, char uplo, char ta, char diag, int m, int n,
    float_complex al, const float_complex *a, int lda, float_complex *b, int ldb) {
    cblas_ctrmm(COL_MAJ, _blas_side(side), _blas_uplo(uplo), _blas_trans(ta), _blas_diag(diag),
                m, n, al, a, lda, b, ldb);
}
static inline void ztrmm_ref(char side, char uplo, char ta, char diag, int m, int n,
    double_complex al, const double_complex *a, int lda, double_complex *b, int ldb) {
    cblas_ztrmm(COL_MAJ, _blas_side(side), _blas_uplo(uplo), _blas_trans(ta), _blas_diag(diag),
                m, n, al, a, lda, b, ldb);
}

/* ---------- TRSM ---------------------------------------------------- */
static inline void ctrsm_ref(char side, char uplo, char ta, char diag, int m, int n,
    float_complex al, const float_complex *a, int lda, float_complex *b, int ldb) {
    cblas_ctrsm(COL_MAJ, _blas_side(side), _blas_uplo(uplo), _blas_trans(ta), _blas_diag(diag),
                m, n, al, a, lda, b, ldb);
}
static inline void ztrsm_ref(char side, char uplo, char ta, char diag, int m, int n,
    double_complex al, const double_complex *a, int lda, double_complex *b, int ldb) {
    cblas_ztrsm(COL_MAJ, _blas_side(side), _blas_uplo(uplo), _blas_trans(ta), _blas_diag(diag),
                m, n, al, a, lda, b, ldb);
}
