/**
 * @file dtbsv.c
 * @brief DTBSV - Double Triangular Banded Solve
 * Solves A*x = b where A is triangular banded
 */

#include <blas_reference.h>

void dtbsv_(const char *uplo, const char *trans, const char *diag,
            const int *n, const int *k, const double *a, const int *lda,
            double *x, const int *incx)
{
    if (*n <= 0) return;
    
    int upper = (*uplo == 'U' || *uplo == 'u');
    int notrans = (*trans == 'N' || *trans == 'n');
    int nounit = (*diag == 'N' || *diag == 'n');
    int kx = (*incx > 0) ? 0 : (*n - 1) * (-*incx);
    
    if (notrans) {
        if (upper) {
            int jx = kx + (*n - 1) * (*incx);
            for (int j = *n - 1; j >= 0; j--) {
                if (nounit) x[jx] /= a[0 + j * (*lda)];
                double temp = x[jx];
                int ix = jx;
                int l = 1;
                for (int i = j - 1; i >= (j - *k > 0 ? j - *k : 0); i--) {
                    ix -= *incx;
                    x[ix] -= temp * a[l + j * (*lda)];
                    l++;
                }
                jx -= *incx;
            }
        } else {
            int jx = kx;
            for (int j = 0; j < *n; j++) {
                if (nounit) x[jx] /= a[0 + j * (*lda)];
                double temp = x[jx];
                int ix = jx;
                int l = 1;
                for (int i = j + 1; i < (j + *k + 1 < *n ? j + *k + 1 : *n); i++) {
                    ix += *incx;
                    x[ix] -= temp * a[l + j * (*lda)];
                    l++;
                }
                jx += *incx;
            }
        }
    } else {
        if (upper) {
            int jx = kx;
            for (int j = 0; j < *n; j++) {
                double temp = x[jx];
                int ix = jx;
                int l = 1;
                for (int i = j - 1; i >= (j - *k > 0 ? j - *k : 0); i--) {
                    ix -= *incx;
                    temp -= a[l + j * (*lda)] * x[ix];
                    l++;
                }
                if (nounit) temp /= a[0 + j * (*lda)];
                x[jx] = temp;
                jx += *incx;
            }
        } else {
            int jx = kx + (*n - 1) * (*incx);
            for (int j = *n - 1; j >= 0; j--) {
                double temp = x[jx];
                int ix = jx;
                int l = 1;
                for (int i = j + 1; i < (j + *k + 1 < *n ? j + *k + 1 : *n); i++) {
                    ix += *incx;
                    temp -= a[l + j * (*lda)] * x[ix];
                    l++;
                }
                if (nounit) temp /= a[0 + j * (*lda)];
                x[jx] = temp;
                jx -= *incx;
            }
        }
    }
}

