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
extern void sgemv_ref(char trans, int m, int n, float alpha, const float *a, int lda,
                      const float *x, int incx, float beta, float *y, int incy);
extern void dgemv_ref(char trans, int m, int n, double alpha, const double *a, int lda,
                      const double *x, int incx, double beta, double *y, int incy);

/**
 * SGEMV - Single precision general matrix-vector multiply (Fortran wrapper)
 * Fortran signature: SUBROUTINE SGEMV(TRANS, M, N, ALPHA, A, LDA, X, INCX, BETA, Y, INCY)
 * C wrapper receives: all parameters by pointer
 */
void sgemv_(char *trans, int *m, int *n, float *alpha, float *a, int *lda,
            float *x, int *incx, float *beta, float *y, int *incy)
{
    if (!trans || !m || !n || !alpha || !a || !lda || !x || !incx || !beta || !y || !incy)
        return;
    
    sgemv_ref(*trans, *m, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

/**
 * DGEMV - Double precision general matrix-vector multiply (Fortran wrapper)
 */
void dgemv_(char *trans, int *m, int *n, double *alpha, double *a, int *lda,
            double *x, int *incx, double *beta, double *y, int *incy)
{
    if (!trans || !m || !n || !alpha || !a || !lda || !x || !incx || !beta || !y || !incy)
        return;
    
    dgemv_ref(*trans, *m, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}
