/**
 * @file dtpmv.c
 * @brief DTPMV - Double Triangular Packed Matrix-Vector Multiply
 * x := A*x or x := A**T*x where A is triangular in packed storage
 */

#include <blas_reference.h>

void dtpmv_(const char *uplo, const char *trans, const char *diag,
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
                double temp = x[ix + j * (*incx)];
                int k = kk - 1;
                for (int i = j - 1; i >= 0; i--) {
                    temp += ap[k] * x[ix + i * (*incx)];
                    k--;
                }
                if (nounit) temp *= ap[kk];
                x[ix + j * (*incx)] = temp;
                kk -= j + 1;
            }
        } else {
            int kk = 0;
            for (int j = 0; j < *n; j++) {
                double temp = x[ix + j * (*incx)];
                int k = kk + 1;
                for (int i = j + 1; i < *n; i++) {
                    temp += ap[k] * x[ix + i * (*incx)];
                    k++;
                }
                if (nounit) temp *= ap[kk];
                x[ix + j * (*incx)] = temp;
                kk += *n - j;
            }
        }
    } else {
        if (upper) {
            int kk = 0;
            for (int j = 0; j < *n; j++) {
                double temp = x[ix + j * (*incx)];
                if (nounit) temp *= ap[kk];
                int k = kk + 1;
                for (int i = j + 1; i < *n; i++) {
                    temp += ap[k] * x[ix + i * (*incx)];
                    k++;
                }
                x[ix + j * (*incx)] = temp;
                kk += *n - j;
            }
        } else {
            int kk = (*n * (*n + 1)) / 2 - 1;
            for (int j = *n - 1; j >= 0; j--) {
                double temp = x[ix + j * (*incx)];
                if (nounit) temp *= ap[kk];
                int k = kk - 1;
                for (int i = j - 1; i >= 0; i--) {
                    temp += ap[k] * x[ix + i * (*incx)];
                    k--;
                }
                x[ix + j * (*incx)] = temp;
                kk -= j + 1;
            }
        }
    }
}

