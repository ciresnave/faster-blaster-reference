/* dcher2 - Hermitian rank-2 update: A := alpha*x*y^T + alpha*y*x^T + A */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void dcher2_(char *uplo, int *n, double *alpha, double *x, int *incx, double *y,
             int *incy, double *a, int *lda) {
    if (!alpha || !x || !y || !a) {
        return;
    }

    int nn = *n;
    int incx_val = *incx;
    int incy_val = *incy;
    int lda_val = *lda;
    double alph = *alpha;

    if (nn <= 0 || alph == 0.0) {
        return;
    }

    int is_upper = (*uplo == 'U' || *uplo == 'u');

    for (int j = 0; j < nn; j++) {
        int xj = j * incx_val;
        int yj = j * incy_val;
        double temp1 = alph * y[yj];
        double temp2 = alph * x[xj];
        if (is_upper) {
            for (int i = 0; i <= j; i++) {
                int ai = i + (j * lda_val);
                int xi = i * incx_val;
                int yi = i * incy_val;
                a[ai] += (x[xi] * temp1) + (y[yi] * temp2);
            }
        } else {
            for (int i = j; i < nn; i++) {
                int ai = i + (j * lda_val);
                int xi = i * incx_val;
                int yi = i * incy_val;
                a[ai] += (x[xi] * temp1) + (y[yi] * temp2);
            }
        }
    }
}
