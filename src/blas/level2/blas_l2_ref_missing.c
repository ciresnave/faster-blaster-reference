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

/* ---- Triangular banded solve (TBSV) ------------------------------------- */
/* Solve op(A)*x = b where A is n×n triangular banded.
 * Band storage (col-major, Fortran order):
 *   upper: a[k+i-j + j*lda] = A[i,j] for max(0,j-k)<=i<=j
 *   lower: a[i-j   + j*lda] = A[i,j] for j<=i<=min(n-1,j+k)
 * Modifies x in-place; incx can be negative.
 */

FBR_EXPORT void stbsv_ref(char uplo, char trans, char diag, int n, int k, const float *a, int lda, float *x, int incx) {
    if (n <= 0) return;
    int nounit = (diag == 'N' || diag == 'n');
    int kx = (incx > 0) ? 0 : -(n - 1) * incx;

    if (uplo == 'U' || uplo == 'u') {
        if (trans == 'N' || trans == 'n') {
            /* Solve U*x = b: backward substitution */
            int jx = kx + (n - 1) * incx;
            for (int j = n - 1; j >= 0; j--) {
                if (nounit) x[jx] /= a[k + j * lda];
                float tmp = x[jx];
                int ibeg = (j > k) ? j - k : 0;
                int ix   = jx - incx;
                for (int i = j - 1; i >= ibeg; i--) {
                    x[ix] -= tmp * a[(k + i - j) + j * lda];
                    ix -= incx;
                }
                jx -= incx;
            }
        } else {
            /* Solve U^T*x = b: forward substitution */
            int jx = kx;
            for (int j = 0; j < n; j++) {
                float tmp = x[jx];
                int ibeg = (j > k) ? j - k : 0;
                int ix   = kx + ibeg * incx;
                for (int i = ibeg; i < j; i++) {
                    tmp -= a[(k + i - j) + j * lda] * x[ix];
                    ix += incx;
                }
                if (nounit) tmp /= a[k + j * lda];
                x[jx] = tmp;
                jx += incx;
            }
        }
    } else {
        /* Lower triangular */
        if (trans == 'N' || trans == 'n') {
            /* Solve L*x = b: forward substitution */
            int jx = kx;
            for (int j = 0; j < n; j++) {
                if (nounit) x[jx] /= a[0 + j * lda];
                float tmp = x[jx];
                int kend = ((j + k) <= (n - 1)) ? k : (n - 1 - j);
                int ix   = jx + incx;
                for (int i = j + 1; i <= j + kend; i++) {
                    x[ix] -= tmp * a[(i - j) + j * lda];
                    ix += incx;
                }
                jx += incx;
            }
        } else {
            /* Solve L^T*x = b: backward substitution */
            int jx = kx + (n - 1) * incx;
            for (int j = n - 1; j >= 0; j--) {
                float tmp = x[jx];
                int kend = ((j + k) <= (n - 1)) ? k : (n - 1 - j);
                int ix   = jx + kend * incx;
                for (int i = j + kend; i > j; i--) {
                    tmp -= a[(i - j) + j * lda] * x[ix];
                    ix -= incx;
                }
                if (nounit) tmp /= a[0 + j * lda];
                x[jx] = tmp;
                jx -= incx;
            }
        }
    }
}

FBR_EXPORT void dtbsv_ref(char uplo, char trans, char diag, int n, int k, const double *a, int lda, double *x,
                          int incx) {
    if (n <= 0) return;
    int nounit = (diag == 'N' || diag == 'n');
    int kx = (incx > 0) ? 0 : -(n - 1) * incx;

    if (uplo == 'U' || uplo == 'u') {
        if (trans == 'N' || trans == 'n') {
            int jx = kx + (n - 1) * incx;
            for (int j = n - 1; j >= 0; j--) {
                if (nounit) x[jx] /= a[k + j * lda];
                double tmp = x[jx];
                int ibeg = (j > k) ? j - k : 0;
                int ix   = jx - incx;
                for (int i = j - 1; i >= ibeg; i--) {
                    x[ix] -= tmp * a[(k + i - j) + j * lda];
                    ix -= incx;
                }
                jx -= incx;
            }
        } else {
            int jx = kx;
            for (int j = 0; j < n; j++) {
                double tmp = x[jx];
                int ibeg = (j > k) ? j - k : 0;
                int ix   = kx + ibeg * incx;
                for (int i = ibeg; i < j; i++) {
                    tmp -= a[(k + i - j) + j * lda] * x[ix];
                    ix += incx;
                }
                if (nounit) tmp /= a[k + j * lda];
                x[jx] = tmp;
                jx += incx;
            }
        }
    } else {
        if (trans == 'N' || trans == 'n') {
            int jx = kx;
            for (int j = 0; j < n; j++) {
                if (nounit) x[jx] /= a[0 + j * lda];
                double tmp = x[jx];
                int kend = ((j + k) <= (n - 1)) ? k : (n - 1 - j);
                int ix   = jx + incx;
                for (int i = j + 1; i <= j + kend; i++) {
                    x[ix] -= tmp * a[(i - j) + j * lda];
                    ix += incx;
                }
                jx += incx;
            }
        } else {
            int jx = kx + (n - 1) * incx;
            for (int j = n - 1; j >= 0; j--) {
                double tmp = x[jx];
                int kend = ((j + k) <= (n - 1)) ? k : (n - 1 - j);
                int ix   = jx + kend * incx;
                for (int i = j + kend; i > j; i--) {
                    tmp -= a[(i - j) + j * lda] * x[ix];
                    ix -= incx;
                }
                if (nounit) tmp /= a[0 + j * lda];
                x[jx] = tmp;
                jx -= incx;
            }
        }
    }
}
