/**
 * @file blas_l3_fortran_wrappers.c
 * @brief Fortran-compatible wrappers for BLAS Level 3 operations
 *
 * These wrappers provide the Fortran calling convention (all arguments by pointer,
 * trailing underscore in symbol name) for BLAS Level 3 routines.
 */

#include <blas_reference.h>

/* -------------------------------------------------------------------------
 * SGEMM - Single precision general matrix multiply
 * C := alpha*op(A)*op(B) + beta*C
 * ------------------------------------------------------------------------- */
void sgemm_(char *transa, char *transb, int *m, int *n, int *k,
            float *alpha, const float *a, int *lda,
            const float *b, int *ldb,
            float *beta, float *c, int *ldc) {
    sgemm_ref(*transa, *transb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * DSYMM - Double precision symmetric matrix multiply
 * C := alpha*A*B + beta*C  or  C := alpha*B*A + beta*C
 * ------------------------------------------------------------------------- */
void dsymm_(char *side, char *uplo, int *m, int *n,
            double *alpha, const double *a, int *lda,
            const double *b, int *ldb,
            double *beta, double *c, int *ldc) {
    dsymm_ref(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * SSYMM - Single precision symmetric matrix multiply
 * ------------------------------------------------------------------------- */
void ssymm_(char *side, char *uplo, int *m, int *n,
            float *alpha, const float *a, int *lda,
            const float *b, int *ldb,
            float *beta, float *c, int *ldc) {
    ssymm_ref(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * DSYRK - Double precision symmetric rank-k update
 * C := alpha*A*A^T + beta*C  or  C := alpha*A^T*A + beta*C
 * ------------------------------------------------------------------------- */
void dsyrk_(char *uplo, char *trans, int *n, int *k,
            double *alpha, const double *a, int *lda,
            double *beta, double *c, int *ldc) {
    dsyrk_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * SSYRK - Single precision symmetric rank-k update
 * ------------------------------------------------------------------------- */
void ssyrk_(char *uplo, char *trans, int *n, int *k,
            float *alpha, const float *a, int *lda,
            float *beta, float *c, int *ldc) {
    ssyrk_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * DTRMM - Double precision triangular matrix multiply
 * B := alpha*op(A)*B  or  B := alpha*B*op(A)
 * ------------------------------------------------------------------------- */
void dtrmm_(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            double *alpha, const double *a, int *lda,
            double *b, int *ldb) {
    dtrmm_ref(*side, *uplo, *transa, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

/* -------------------------------------------------------------------------
 * STRMM - Single precision triangular matrix multiply
 * ------------------------------------------------------------------------- */
void strmm_(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            float *alpha, const float *a, int *lda,
            float *b, int *ldb) {
    strmm_ref(*side, *uplo, *transa, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

/* -------------------------------------------------------------------------
 * DTRSM - Double precision triangular solve with multiple RHS
 * Solves op(A)*X = alpha*B  or  X*op(A) = alpha*B
 * ------------------------------------------------------------------------- */
void dtrsm_(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            double *alpha, const double *a, int *lda,
            double *b, int *ldb) {
    dtrsm_ref(*side, *uplo, *transa, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

/* -------------------------------------------------------------------------
 * STRSM - Single precision triangular solve with multiple RHS
 * ------------------------------------------------------------------------- */
void strsm_(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            float *alpha, const float *a, int *lda,
            float *b, int *ldb) {
    strsm_ref(*side, *uplo, *transa, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

/* -------------------------------------------------------------------------
 * DGEMM - Double precision general matrix multiply
 * C := alpha*op(A)*op(B) + beta*C
 * ------------------------------------------------------------------------- */
void dgemm_(char *transa, char *transb, int *m, int *n, int *k,
            double *alpha, const double *a, int *lda,
            const double *b, int *ldb,
            double *beta, double *c, int *ldc) {
    dgemm_ref(*transa, *transb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * DSYR2K - Double precision symmetric rank-2k update
 * C := alpha*A*B^T + alpha*B*A^T + beta*C  (or with transposes)
 * ------------------------------------------------------------------------- */
void dsyr2k_(char *uplo, char *trans, int *n, int *k,
             double *alpha, const double *a, int *lda,
             const double *b, int *ldb,
             double *beta, double *c, int *ldc) {
    dsyr2k_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * SSYR2K - Single precision symmetric rank-2k update
 * ------------------------------------------------------------------------- */
void ssyr2k_(char *uplo, char *trans, int *n, int *k,
             float *alpha, const float *a, int *lda,
             const float *b, int *ldb,
             float *beta, float *c, int *ldc) {
    ssyr2k_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * CGEMM - Complex single precision general matrix multiply
 * C := alpha*op(A)*op(B) + beta*C
 * ------------------------------------------------------------------------- */
void cgemm_(const char *transa, const char *transb, int *m, int *n, int *k, float _Complex *alpha,
            const float _Complex *a, int *lda, const float _Complex *b, int *ldb, float _Complex *beta,
            float _Complex *c, int *ldc) {
    cgemm_ref(*transa, *transb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * ZGEMM - Complex double precision general matrix multiply
 * C := alpha*op(A)*op(B) + beta*C
 * ------------------------------------------------------------------------- */
void zgemm_(const char *transa, const char *transb, int *m, int *n, int *k, double _Complex *alpha,
            const double _Complex *a, int *lda, const double _Complex *b, int *ldb, double _Complex *beta,
            double _Complex *c, int *ldc) {
    zgemm_ref(*transa, *transb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * CHEMM - Complex single Hermitian matrix-matrix multiply
 * C := alpha*A*B + beta*C  or  C := alpha*B*A + beta*C  (A Hermitian)
 * ------------------------------------------------------------------------- */
void chemm_(char *side, char *uplo, int *m, int *n, float _Complex *alpha, const float _Complex *A, int *lda,
            const float _Complex *B, int *ldb, float _Complex *beta, float _Complex *C, int *ldc) {
    chemm_ref(*side, *uplo, *m, *n, *alpha, A, *lda, B, *ldb, *beta, C, *ldc);
}

/* -------------------------------------------------------------------------
 * ZHEMM - Complex double Hermitian matrix-matrix multiply
 * ------------------------------------------------------------------------- */
void zhemm_(char *side, char *uplo, int *m, int *n, double _Complex *alpha, const double _Complex *A, int *lda,
            const double _Complex *B, int *ldb, double _Complex *beta, double _Complex *C, int *ldc) {
    zhemm_ref(*side, *uplo, *m, *n, *alpha, A, *lda, B, *ldb, *beta, C, *ldc);
}

/* -------------------------------------------------------------------------
 * CSYMM - Complex single symmetric matrix-matrix multiply
 * ------------------------------------------------------------------------- */
void csymm_(char *side, char *uplo, int *m, int *n, float _Complex *alpha, const float _Complex *A, int *lda,
            const float _Complex *B, int *ldb, float _Complex *beta, float _Complex *C, int *ldc) {
    csymm_ref(*side, *uplo, *m, *n, *alpha, A, *lda, B, *ldb, *beta, C, *ldc);
}

/* -------------------------------------------------------------------------
 * ZSYMM - Complex double symmetric matrix-matrix multiply
 * ------------------------------------------------------------------------- */
void zsymm_(char *side, char *uplo, int *m, int *n, double _Complex *alpha, const double _Complex *A, int *lda,
            const double _Complex *B, int *ldb, double _Complex *beta, double _Complex *C, int *ldc) {
    zsymm_ref(*side, *uplo, *m, *n, *alpha, A, *lda, B, *ldb, *beta, C, *ldc);
}

/* -------------------------------------------------------------------------
 * CHERK - Complex single Hermitian rank-k update
 * C := alpha*A*A^H + beta*C  (alpha, beta are real)
 * ------------------------------------------------------------------------- */
void cherk_(char *uplo, char *trans, int *n, int *k, float *alpha, const float _Complex *A, int *lda,
            float *beta, float _Complex *C, int *ldc) {
    cherk_ref(*uplo, *trans, *n, *k, *alpha, A, *lda, *beta, C, *ldc);
}

/* -------------------------------------------------------------------------
 * ZHERK - Complex double Hermitian rank-k update
 * C := alpha*A*A^H + beta*C  (alpha, beta are real double)
 * ------------------------------------------------------------------------- */
void zherk_(char *uplo, char *trans, int *n, int *k, double *alpha, const double _Complex *A, int *lda,
            double *beta, double _Complex *C, int *ldc) {
    zherk_ref(*uplo, *trans, *n, *k, *alpha, A, *lda, *beta, C, *ldc);
}

/* -------------------------------------------------------------------------
 * CHER2K - Complex single Hermitian rank-2k update
 * C := alpha*A*B^H + conj(alpha)*B*A^H + beta*C  (beta is real)
 * Note: cher2k_ref takes (trans, uplo, ...) order
 * ------------------------------------------------------------------------- */
void cher2k_(char *uplo, char *trans, int *n, int *k, float _Complex *alpha,
             const float _Complex *A, int *lda, const float _Complex *B, int *ldb,
             float *beta, float _Complex *C, int *ldc) {
    cher2k_ref(*uplo, *trans, *n, *k, *alpha, A, *lda, B, *ldb, *beta, C, *ldc);
}

/* -------------------------------------------------------------------------
 * ZHER2K - Complex double Hermitian rank-2k update
 * C := alpha*A*B^H + conj(alpha)*B*A^H + beta*C  (beta is real double)
 * Note: zher2k_ref takes (trans, uplo, ...) order
 * ------------------------------------------------------------------------- */
void zher2k_(char *uplo, char *trans, int *n, int *k, double _Complex *alpha,
             const double _Complex *A, int *lda, const double _Complex *B, int *ldb,
             double *beta, double _Complex *C, int *ldc) {
    zher2k_ref(*uplo, *trans, *n, *k, *alpha, A, *lda, B, *ldb, *beta, C, *ldc);
}

/* -------------------------------------------------------------------------
 * CSYRK - Complex single symmetric rank-k update
 * C := alpha*A*A^T + beta*C  or  C := alpha*A^T*A + beta*C
 * ------------------------------------------------------------------------- */
void csyrk_(char *uplo, char *trans, int *n, int *k, float _Complex *alpha, float _Complex *a, int *lda,
            float _Complex *beta, float _Complex *c, int *ldc) {
    csyrk_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * ZSYRK - Complex double symmetric rank-k update
 * ------------------------------------------------------------------------- */
void zsyrk_(char *uplo, char *trans, int *n, int *k, double _Complex *alpha, double _Complex *a, int *lda,
            double _Complex *beta, double _Complex *c, int *ldc) {
    zsyrk_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * CSYR2K - Complex single symmetric rank-2k update
 * C := alpha*A*B^T + alpha*B*A^T + beta*C
 * ------------------------------------------------------------------------- */
void csyr2k_(char *uplo, char *trans, int *n, int *k, float _Complex *alpha, float _Complex *a, int *lda,
             float _Complex *b, int *ldb, float _Complex *beta, float _Complex *c, int *ldc) {
    csyr2k_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * ZSYR2K - Complex double symmetric rank-2k update
 * ------------------------------------------------------------------------- */
void zsyr2k_(char *uplo, char *trans, int *n, int *k, double _Complex *alpha, double _Complex *a, int *lda,
             double _Complex *b, int *ldb, double _Complex *beta, double _Complex *c, int *ldc) {
    zsyr2k_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * CTRMM - Complex single triangular matrix-matrix multiply
 * B := alpha*op(A)*B  or  B := alpha*B*op(A)  (A triangular)
 * ------------------------------------------------------------------------- */
void ctrmm_(char *side, char *uplo, char *transa, char *diag, int *m, int *n,
            float _Complex *alpha, float _Complex *a, int *lda, float _Complex *b, int *ldb) {
    ctrmm_ref(*side, *uplo, *transa, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

/* -------------------------------------------------------------------------
 * ZTRMM - Complex double triangular matrix-matrix multiply
 * ------------------------------------------------------------------------- */
void ztrmm_(char *side, char *uplo, char *transa, char *diag, int *m, int *n,
            double _Complex *alpha, double _Complex *a, int *lda, double _Complex *b, int *ldb) {
    ztrmm_ref(*side, *uplo, *transa, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

/* dtrsm: no-underscore C alias for Fortran-convention dtrsm_ */
void dtrsm(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            double *alpha, const double *a, int *lda,
            double *b, int *ldb) {
    dtrsm_(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb);
}

/* strsm: no-underscore C alias for Fortran-convention strsm_ */
void strsm(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            float *alpha, const float *a, int *lda,
            float *b, int *ldb) {
    strsm_(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb);
}
