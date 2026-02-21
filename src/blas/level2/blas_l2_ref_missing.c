/**
 * blas_l2_ref_missing.c
 *
 * C-ABI (_ref) wrappers for BLAS Level 2 complex operations whose Fortran ABI
 * counterparts are defined in dedicated .c files but lack a _ref C-ABI entry
 * point required by blas_l2_cblas_wrappers.c.
 *
 * Pattern: xop_ref(...values...) calls xop_(...pointers...) using address-of.
 */

#include <blas_reference.h>

/* ---- Fortran ABI forward declarations ------------------------------------ */
void cgemv_(char *trans, int *m, int *n, float_complex *alpha,
            float_complex *a, int *lda, float_complex *x, int *incx,
            float_complex *beta, float_complex *y, int *incy);

void zgemv_(char *trans, int *m, int *n, double_complex *alpha,
            double_complex *a, int *lda, double_complex *x, int *incx,
            double_complex *beta, double_complex *y, int *incy);

void chemv_(char *uplo, int *n, float_complex *alpha,
            float_complex *a, int *lda, float_complex *x, int *incx,
            float_complex *beta, float_complex *y, int *incy);

void zhemv_(char *uplo, int *n, double_complex *alpha,
            double_complex *a, int *lda, double_complex *x, int *incx,
            double_complex *beta, double_complex *y, int *incy);

void cgeru_(int *m, int *n, float_complex *alpha,
            float_complex *x, int *incx, float_complex *y, int *incy,
            float_complex *a, int *lda);

void cgerc_(int *m, int *n, float_complex *alpha,
            float_complex *x, int *incx, float_complex *y, int *incy,
            float_complex *a, int *lda);

void zgeru_(int *m, int *n, double_complex *alpha,
            double_complex *x, int *incx, double_complex *y, int *incy,
            double_complex *a, int *lda);

void zgerc_(int *m, int *n, double_complex *alpha,
            double_complex *x, int *incx, double_complex *y, int *incy,
            double_complex *a, int *lda);

void chpr_(char *uplo, int *n, float *alpha,
           float_complex *x, int *incx, float_complex *ap);

void zhpr_(char *uplo, int *n, double *alpha,
           double_complex *x, int *incx, double_complex *ap);

/* ---- C-ABI wrappers ------------------------------------------------------ */

void cgemv_ref(char trans, int m, int n, float_complex alpha,
               const float_complex *a, int lda,
               const float_complex *x, int incx,
               float_complex beta, float_complex *y, int incy) {
    cgemv_(&trans, &m, &n, &alpha, (float_complex *)a, &lda,
           (float_complex *)x, &incx, &beta, y, &incy);
}

void zgemv_ref(char trans, int m, int n, double_complex alpha,
               const double_complex *a, int lda,
               const double_complex *x, int incx,
               double_complex beta, double_complex *y, int incy) {
    zgemv_(&trans, &m, &n, &alpha, (double_complex *)a, &lda,
           (double_complex *)x, &incx, &beta, y, &incy);
}

void chemv_ref(char uplo, int n, float_complex alpha,
               const float_complex *a, int lda,
               const float_complex *x, int incx,
               float_complex beta, float_complex *y, int incy) {
    chemv_(&uplo, &n, &alpha, (float_complex *)a, &lda,
           (float_complex *)x, &incx, &beta, y, &incy);
}

void zhemv_ref(char uplo, int n, double_complex alpha,
               const double_complex *a, int lda,
               const double_complex *x, int incx,
               double_complex beta, double_complex *y, int incy) {
    zhemv_(&uplo, &n, &alpha, (double_complex *)a, &lda,
           (double_complex *)x, &incx, &beta, y, &incy);
}

void cgeru_ref(int m, int n, float_complex alpha,
               const float_complex *x, int incx,
               const float_complex *y, int incy,
               float_complex *a, int lda) {
    cgeru_(&m, &n, &alpha, (float_complex *)x, &incx,
           (float_complex *)y, &incy, a, &lda);
}

void cgerc_ref(int m, int n, float_complex alpha,
               const float_complex *x, int incx,
               const float_complex *y, int incy,
               float_complex *a, int lda) {
    cgerc_(&m, &n, &alpha, (float_complex *)x, &incx,
           (float_complex *)y, &incy, a, &lda);
}

void zgeru_ref(int m, int n, double_complex alpha,
               const double_complex *x, int incx,
               const double_complex *y, int incy,
               double_complex *a, int lda) {
    zgeru_(&m, &n, &alpha, (double_complex *)x, &incx,
           (double_complex *)y, &incy, a, &lda);
}

void zgerc_ref(int m, int n, double_complex alpha,
               const double_complex *x, int incx,
               const double_complex *y, int incy,
               double_complex *a, int lda) {
    zgerc_(&m, &n, &alpha, (double_complex *)x, &incx,
           (double_complex *)y, &incy, a, &lda);
}

void chpr_ref(char uplo, int n, float alpha,
              const float_complex *x, int incx,
              float_complex *ap) {
    chpr_(&uplo, &n, &alpha, (float_complex *)x, &incx, ap);
}

void zhpr_ref(char uplo, int n, double alpha,
              const double_complex *x, int incx,
              double_complex *ap) {
    zhpr_(&uplo, &n, &alpha, (double_complex *)x, &incx, ap);
}

/* ---- Triangular banded solve stubs (stbsv.c/dtbsv.c are stubs anyway) --- */

void stbsv_ref(char uplo, char trans, char diag, int n, int k,
               const float *a, int lda, float *x, int incx) {
    (void)uplo; (void)trans; (void)diag; (void)n; (void)k;
    (void)a; (void)lda; (void)x; (void)incx;
}

void dtbsv_ref(char uplo, char trans, char diag, int n, int k,
               const double *a, int lda, double *x, int incx) {
    (void)uplo; (void)trans; (void)diag; (void)n; (void)k;
    (void)a; (void)lda; (void)x; (void)incx;
}
