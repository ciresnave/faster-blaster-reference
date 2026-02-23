/**
 * @file blas_l2_fortran_wrappers.c
 * @brief Fortran-compatible wrappers for BLAS Level 2 operations
 *
 * BLAS routines traditionally use Fortran calling convention:
 * - All parameters passed by reference (pointers)
 * - Character parameters as char* instead of char
 * - Returns void instead of scalar values
 *
 * These wrappers convert from Fortran convention to C calling convention,
 * then call the C reference implementations (sgemv_ref, dgemv_ref, etc.)
 */

/* Forward declarations of C reference implementations - ONLY for operations that exist */
extern void sgemv_ref(char trans, int m, int n, float alpha, const float *a, int lda, const float *x, int incx,
                      float beta, float *y, int incy);
extern void dgemv_ref(char trans, int m, int n, double alpha, const double *a, int lda, const double *x, int incx,
                      double beta, double *y, int incy);

/**
 * SGEMV - Single precision general matrix-vector multiply (Fortran wrapper)
 * Fortran signature: SUBROUTINE SGEMV(TRANS, M, N, ALPHA, A, LDA, X, INCX, BETA, Y, INCY)
 * C wrapper receives: all parameters by pointer
 */
void sgemv_(char *trans, int *m, int *n, float *alpha, float *a, int *lda, float *x, int *incx, float *beta, float *y,
            int *incy) {
    if (!trans || !m || !n || !alpha || !a || !lda || !x || !incx || !beta || !y || !incy)
        return;

    sgemv_ref(*trans, *m, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

/**
 * DGEMV - Double precision general matrix-vector multiply (Fortran wrapper)
 */
void dgemv_(char *trans, int *m, int *n, double *alpha, double *a, int *lda, double *x, int *incx, double *beta,
            double *y, int *incy) {
    if (!trans || !m || !n || !alpha || !a || !lda || !x || !incx || !beta || !y || !incy)
        return;

    dgemv_ref(*trans, *m, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

// ============================================================================
// GENERAL BANDED MATRIX-VECTOR (GBMV) - 2 operations
// ============================================================================

extern void sgbmv_ref(char trans, int m, int n, int kl, int ku, float alpha, const float *a, int lda, const float *x,
                      int incx, float beta, float *y, int incy);
extern void dgbmv_ref(char trans, int m, int n, int kl, int ku, double alpha, const double *a, int lda, const double *x,
                      int incx, double beta, double *y, int incy);

/**
 * SGBMV - Single precision general banded matrix-vector multiply
 */
void sgbmv_(char *trans, int *m, int *n, int *kl, int *ku, float *alpha, float *a, int *lda, float *x, int *incx,
            float *beta, float *y, int *incy) {
    if (!trans || !m || !n || !kl || !ku || !alpha || !a || !lda || !x || !incx || !beta || !y || !incy)
        return;
    sgbmv_ref(*trans, *m, *n, *kl, *ku, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

/**
 * DGBMV - Double precision general banded matrix-vector multiply
 */
void dgbmv_(char *trans, int *m, int *n, int *kl, int *ku, double *alpha, double *a, int *lda, double *x, int *incx,
            double *beta, double *y, int *incy) {
    if (!trans || !m || !n || !kl || !ku || !alpha || !a || !lda || !x || !incx || !beta || !y || !incy)
        return;
    dgbmv_ref(*trans, *m, *n, *kl, *ku, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

// ============================================================================
// RANK-1 UPDATE (GER) - 2 operations
// ============================================================================

extern void sger_ref(int m, int n, float alpha, const float *x, int incx, const float *y, int incy, float *a, int lda);
extern void dger_ref(int m, int n, double alpha, const double *x, int incx, const double *y, int incy, double *a,
                     int lda);

/**
 * SGER - Single precision rank-1 update
 */
void sger_(int *m, int *n, float *alpha, float *x, int *incx, float *y, int *incy, float *a, int *lda) {
    if (!m || !n || !alpha || !x || !incx || !y || !incy || !a || !lda)
        return;
    sger_ref(*m, *n, *alpha, x, *incx, y, *incy, a, *lda);
}

/**
 * DGER - Double precision rank-1 update
 */
void dger_(int *m, int *n, double *alpha, double *x, int *incx, double *y, int *incy, double *a, int *lda) {
    if (!m || !n || !alpha || !x || !incx || !y || !incy || !a || !lda)
        return;
    dger_ref(*m, *n, *alpha, x, *incx, y, *incy, a, *lda);
}

// ============================================================================
// SYMMETRIC MATRIX-VECTOR (SYMV) - 2 operations
// ============================================================================

extern void ssymv_ref(char uplo, int n, float alpha, const float *a, int lda, const float *x, int incx, float beta,
                      float *y, int incy);
extern void dsymv_ref(char uplo, int n, double alpha, const double *a, int lda, const double *x, int incx, double beta,
                      double *y, int incy);

/**
 * SSYMV - Single precision symmetric matrix-vector multiply
 */
void ssymv_(char *uplo, int *n, float *alpha, float *a, int *lda, float *x, int *incx, float *beta, float *y,
            int *incy) {
    if (!uplo || !n || !alpha || !a || !lda || !x || !incx || !beta || !y || !incy)
        return;
    ssymv_ref(*uplo, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

/**
 * DSYMV - Double precision symmetric matrix-vector multiply
 */
void dsymv_(char *uplo, int *n, double *alpha, double *a, int *lda, double *x, int *incx, double *beta, double *y,
            int *incy) {
    if (!uplo || !n || !alpha || !a || !lda || !x || !incx || !beta || !y || !incy)
        return;
    dsymv_ref(*uplo, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

// ============================================================================
// SYMMETRIC RANK-1 UPDATE (SYR) - 2 operations
// ============================================================================

extern void ssyr_ref(char uplo, int n, float alpha, const float *x, int incx, float *a, int lda);
extern void dsyr_ref(char uplo, int n, double alpha, const double *x, int incx, double *a, int lda);

/**
 * SSYR - Single precision symmetric rank-1 update
 */
void ssyr_(char *uplo, int *n, float *alpha, float *x, int *incx, float *a, int *lda) {
    if (!uplo || !n || !alpha || !x || !incx || !a || !lda)
        return;
    ssyr_ref(*uplo, *n, *alpha, x, *incx, a, *lda);
}

/**
 * DSYR - Double precision symmetric rank-1 update
 */
void dsyr_(char *uplo, int *n, double *alpha, double *x, int *incx, double *a, int *lda) {
    if (!uplo || !n || !alpha || !x || !incx || !a || !lda)
        return;
    dsyr_ref(*uplo, *n, *alpha, x, *incx, a, *lda);
}

// ============================================================================
// SYMMETRIC RANK-2 UPDATE (SYR2) - 2 operations
// ============================================================================

extern void ssyr2_ref(char uplo, int n, float alpha, const float *x, int incx, const float *y, int incy, float *a,
                      int lda);
extern void dsyr2_ref(char uplo, int n, double alpha, const double *x, int incx, const double *y, int incy, double *a,
                      int lda);

/**
 * SSYR2 - Single precision symmetric rank-2 update
 */
void ssyr2_(char *uplo, int *n, float *alpha, float *x, int *incx, float *y, int *incy, float *a, int *lda) {
    if (!uplo || !n || !alpha || !x || !incx || !y || !incy || !a || !lda)
        return;
    ssyr2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, a, *lda);
}

/**
 * DSYR2 - Double precision symmetric rank-2 update
 */
void dsyr2_(char *uplo, int *n, double *alpha, double *x, int *incx, double *y, int *incy, double *a, int *lda) {
    if (!uplo || !n || !alpha || !x || !incx || !y || !incy || !a || !lda)
        return;
    dsyr2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, a, *lda);
}

// ============================================================================
// TRIANGULAR MATRIX-VECTOR (TRMV) - 2 operations
// ============================================================================

extern void strmv_ref(char uplo, char transa, char diag, int n, const float *a, int lda, float *x, int incx);
extern void dtrmv_ref(char uplo, char transa, char diag, int n, const double *a, int lda, double *x, int incx);

/**
 * STRMV - Single precision triangular matrix-vector multiply
 */
void strmv_(char *uplo, char *transa, char *diag, int *n, float *a, int *lda, float *x, int *incx) {
    if (!uplo || !transa || !diag || !n || !a || !lda || !x || !incx)
        return;
    strmv_ref(*uplo, *transa, *diag, *n, a, *lda, x, *incx);
}

/**
 * DTRMV - Double precision triangular matrix-vector multiply
 */
void dtrmv_(char *uplo, char *transa, char *diag, int *n, double *a, int *lda, double *x, int *incx) {
    if (!uplo || !transa || !diag || !n || !a || !lda || !x || !incx)
        return;
    dtrmv_ref(*uplo, *transa, *diag, *n, a, *lda, x, *incx);
}

// ============================================================================
// TRIANGULAR SOLVE (TRSV) - 2 operations
// ============================================================================

extern void strsv_ref(char uplo, char transa, char diag, int n, const float *a, int lda, float *x, int incx);
extern void dtrsv_ref(char uplo, char transa, char diag, int n, const double *a, int lda, double *x, int incx);

/**
 * STRSV - Single precision triangular solve
 */
void strsv_(char *uplo, char *transa, char *diag, int *n, float *a, int *lda, float *x, int *incx) {
    if (!uplo || !transa || !diag || !n || !a || !lda || !x || !incx)
        return;
    strsv_ref(*uplo, *transa, *diag, *n, a, *lda, x, *incx);
}

/**
 * DTRSV - Double precision triangular solve
 */
void dtrsv_(char *uplo, char *transa, char *diag, int *n, double *a, int *lda, double *x, int *incx) {
    if (!uplo || !transa || !diag || !n || !a || !lda || !x || !incx)
        return;
    dtrsv_ref(*uplo, *transa, *diag, *n, a, *lda, x, *incx);
}

// ============================================================================
// COMPLEX SYMMETRIC MATRIX-VECTOR (CSYMV/ZSYMV) - 2 operations
// ============================================================================

extern void csymv_ref(char uplo, int n, float _Complex alpha, const float _Complex *a, int lda,
                      const float _Complex *x, int incx, float _Complex beta, float _Complex *y, int incy);
extern void zsymv_ref(char uplo, int n, double _Complex alpha, const double _Complex *a, int lda,
                      const double _Complex *x, int incx, double _Complex beta, double _Complex *y, int incy);

/**
// CSYMV - Complex single precision symmetric matrix-vector multiply (Fortran wrapper)
// Note: Implemented in csymv.c - do not redefine here

// ZSYMV - Complex double precision symmetric matrix-vector multiply (Fortran wrapper)
// Note: Implemented in zsymv.c - do not redefine here

// ============================================================================
// COMPLEX SYMMETRIC RANK-1 UPDATE (CSYR/ZSYR) - 2 operations
// ============================================================================

extern void csyr_ref(char uplo, int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex *a,
                     int lda);
extern void zsyr_ref(char uplo, int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex *a,
                     int lda);

// CSYR - Complex single precision symmetric rank-1 update (Fortran wrapper)
void csyr_(char *uplo, int *n, float _Complex *alpha, float _Complex *x, int *incx, float _Complex *a, int *lda) {
    if (!uplo || !n || !alpha || !x || !incx || !a || !lda)
        return;
    csyr_ref(*uplo, *n, *alpha, x, *incx, a, *lda);
}

// ZSYR - Complex double precision symmetric rank-1 update (Fortran wrapper)
void zsyr_(char *uplo, int *n, double _Complex *alpha, double _Complex *x, int *incx, double _Complex *a, int *lda) {
    if (!uplo || !n || !alpha || !x || !incx || !a || !lda)
        return;
    zsyr_ref(*uplo, *n, *alpha, x, *incx, a, *lda);
}

// ============================================================================
// COMPLEX SYMMETRIC RANK-2 UPDATE (CSYR2/ZSYR2) - 2 operations
// ============================================================================

extern void csyr2_ref(char uplo, int n, float _Complex alpha, const float _Complex *x, int incx,
                      const float _Complex *y, int incy, float _Complex *a, int lda);
extern void zsyr2_ref(char uplo, int n, double _Complex alpha, const double _Complex *x, int incx,
                      const double _Complex *y, int incy, double _Complex *a, int lda);

/**
 * CSYR2 - Complex single precision symmetric rank-2 update (Fortran wrapper)
 */
void csyr2_(char *uplo, int *n, float _Complex *alpha, float _Complex *x, int *incx, float _Complex *y, int *incy,
            float _Complex *a, int *lda) {
    // Stub: csyr2_ref not yet implemented
}

/**
 * ZSYR2 - Complex double precision symmetric rank-2 update (Fortran wrapper)
 */
void zsyr2_(char *uplo, int *n, double _Complex *alpha, double _Complex *x, int *incx, double _Complex *y, int *incy,
            double _Complex *a, int *lda) {
    // Stub: zsyr2_ref not yet implemented
}

// ============================================================================
// COMPLEX SYMMETRIC PACKED MATRIX-VECTOR (CSPMV/ZSPMV) - 2 operations
// ============================================================================

extern void cspmv_ref(char uplo, int n, float _Complex alpha, const float _Complex *ap, const float _Complex *x,
                      int incx, float _Complex beta, float _Complex *y, int incy);
extern void zspmv_ref(char uplo, int n, double _Complex alpha, const double _Complex *ap, const double _Complex *x,
                      int incx, double _Complex beta, double _Complex *y, int incy);
extern void cher2_ref(char uplo, int n, float _Complex alpha, const float _Complex *x, int incx,
                      const float _Complex *y, int incy, float _Complex *A, int lda);
extern void zher2_ref(char uplo, int n, double _Complex alpha, const double _Complex *x, int incx,
                      const double _Complex *y, int incy, double _Complex *A, int lda);

/**
 * CSPMV - Complex single precision symmetric packed matrix-vector multiply (Fortran wrapper)
 */
void cspmv_(char *uplo, int *n, float _Complex *alpha, float _Complex *ap, float _Complex *x, int *incx,
            float _Complex *beta, float _Complex *y, int *incy) {
    if (!uplo || !n || !alpha || !ap || !x || !incx || !beta || !y || !incy)
        return;
    cspmv_ref(*uplo, *n, *alpha, ap, x, *incx, *beta, y, *incy);
}

/**
 * ZSPMV - Complex double precision symmetric packed matrix-vector multiply (Fortran wrapper)
 */
void zspmv_(char *uplo, int *n, double _Complex *alpha, double _Complex *ap, double _Complex *x, int *incx,
            double _Complex *beta, double _Complex *y, int *incy) {
    if (!uplo || !n || !alpha || !ap || !x || !incx || !beta || !y || !incy)
        return;
    zspmv_ref(*uplo, *n, *alpha, ap, x, *incx, *beta, y, *incy);
}

/* -------------------------------------------------------------------------
 * ZHER2 - Double complex Hermitian rank-2 update
 * A := alpha*x*y^H + conj(alpha)*y*x^H + A
 * ------------------------------------------------------------------------- */
void zher2_(char *uplo, int *n, double _Complex *alpha, const double _Complex *x, int *incx, const double _Complex *y,
            int *incy, double _Complex *a, int *lda) {
    zher2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, a, *lda);
}

/* -------------------------------------------------------------------------
 * CHER2 - Complex single Hermitian rank-2 update
 * A := alpha*x*y^H + conj(alpha)*y*x^H + A
 * ------------------------------------------------------------------------- */
void cher2_(char *uplo, int *n, float _Complex *alpha, const float _Complex *x, int *incx, const float _Complex *y,
            int *incy, float _Complex *a, int *lda) {
    cher2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, a, *lda);
}

/* -------------------------------------------------------------------------
 * CSPR - Complex single precision Symmetric packed rank-1 update
 * AP := AP + alpha*x*x^T  (NOT conjugate-transpose, symmetric not Hermitian)
 * ------------------------------------------------------------------------- */
extern void cspr_ref(char uplo, int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex *AP);

void cspr_(char *uplo, int *n, float _Complex *alpha, float _Complex *x, int *incx, float _Complex *AP) {
    if (!uplo || !n || !alpha || !x || !incx || !AP)
        return;
    cspr_ref(*uplo, *n, *alpha, x, *incx, AP);
}

/* -------------------------------------------------------------------------
 * ZSPR - Complex double precision Symmetric packed rank-1 update
 * AP := AP + alpha*x*x^T
 * ------------------------------------------------------------------------- */
extern void zspr_ref(char uplo, int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex *AP);

void zspr_(char *uplo, int *n, double _Complex *alpha, double _Complex *x, int *incx, double _Complex *AP) {
    if (!uplo || !n || !alpha || !x || !incx || !AP)
        return;
    zspr_ref(*uplo, *n, *alpha, x, *incx, AP);
}
