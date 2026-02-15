#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/* zgerc - Rank-1 update conjugated (complex double) */
BLAS_L2_KERNEL
void zgerc_(int *m, int *n, double_complex *alpha, double_complex *x, int *incx, double_complex *y, int *incy,
            double_complex *a, int *lda) {
    int i, j, ix, jy;
    double_complex temp;
    if (*m == 0 || *n == 0)
        return;
    if (__real__(*alpha) == 0.0 && __imag__(*alpha) == 0.0)
        return;
    jy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
    for (j = 0; j < *n; j++) {
        if (__real__(y[jy]) != 0.0 || __imag__(y[jy]) != 0.0) {
            temp = (*alpha) * (__real__(y[jy]) - __imag__(y[jy]) * 1.0i);
            ix = (*incx > 0) ? 0 : (1 - *m) * (*incx);
            for (i = 0; i < *m; i++) {
                a[i + j * (*lda)] += x[ix] * temp;
                ix += *incx;
            }
        }
        jy += *incy;
    }
}
