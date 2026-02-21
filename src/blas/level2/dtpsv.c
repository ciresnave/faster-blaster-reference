/**
 * @file dtpsv.c
 * @brief DTPSV - Double Triangular Packed Solve
 * Solves A*x = b or A**T*x = b where A is triangular in packed storage
 */

#include <blas_reference.h>

void dtpsv_(const char *uplo, const char *trans, const char *diag,
            const int *n, const double *ap, double *x, const int *incx)
{
    if (*n <= 0) return;
    
    int upper = (*uplo == 'U' || *uplo == 'u');
    int notrans = (*trans == 'N' || *trans == 'n');
    int nounit = (*diag == 'N' || *diag == 'n');
    int ix = (*incx > 0) ? 0 : (*n - 1) * (-*incx);
    
    if (notrans) {
        if (upper) {
            int kk = (*n * (*n + 1)) / 2 - 1;
            for (int j = *n - 1; j >= 0; j--) {
                if (nounit) x[ix + j * (*incx)] /= ap[kk];
                double temp = x[ix + j * (*incx)];
                int k = kk - 1;
                for (int i = j - 1; i >= 0; i--) {
                    x[ix + i * (*incx)] -= temp * ap[k];
                    k--;
                }
                kk -= j + 1;
            }
        } else {
            int kk = 0;
            for (int j = 0; j < *n; j++) {
                if (nounit) x[ix + j * (*incx)] /= ap[kk];
                double temp = x[ix + j * (*incx)];
                int k = kk + 1;
                for (int i = j + 1; i < *n; i++) {
                    x[ix + i * (*incx)] -= temp * ap[k];
                    k++;
                }
                kk += *n - j;
            }
        }
    } else {
        if (upper) {
            int kk = 0;
            for (int j = 0; j < *n; j++) {
                double temp = x[ix + j * (*incx)];
                int k = kk + 1;
                for (int i = j + 1; i < *n; i++) {
                    temp -= ap[k] * x[ix + i * (*incx)];
                    k++;
                }
                if (nounit) temp /= ap[kk];
                x[ix + j * (*incx)] = temp;
                kk += *n - j;
            }
        } else {
            int kk = (*n * (*n + 1)) / 2 - 1;
            for (int j = *n - 1; j >= 0; j--) {
                double temp = x[ix + j * (*incx)];
                int k = kk - 1;
                for (int i = j - 1; i >= 0; i--) {
                    temp -= ap[k] * x[ix + i * (*incx)];
                    k--;
                }
                if (nounit) temp /= ap[kk];
                x[ix + j * (*incx)] = temp;
                kk -= j + 1;
            }
        }
    }
}

