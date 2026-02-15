#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/* zhpr - Hermitian packed rank-1 update (complex double) */
BLAS_L2_KERNEL
void zhpr_(char *uplo, int *n, double *alpha, double_complex *x, int *incx, double_complex *ap) {
    int i, j, ix, jx, kk;
    double_complex temp;
    int upper = (*uplo == 'U' || *uplo == 'u');
    if (*n == 0 || *alpha == 0.0)
        return;
    if (upper) {
        jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
        kk = 0;
        for (j = 0; j < *n; j++) {
            if (__real__(x[jx]) != 0.0 || __imag__(x[jx]) != 0.0) {
                double _Complex xconj = __real__(x[jx]) - __imag__(x[jx]) * 1.0i;
                temp = (*alpha) * xconj;
                ix = (*incx > 0) ? 0 : (1 - *n) * (*incx);
                for (i = 0; i <= j; i++) {
                    ap[kk + i] += x[ix] * temp;
                    ix += *incx;
                }
                ap[kk + j] = __real__(ap[kk + j]);
            }
            jx += *incx;
            kk += j + 1;
        }
    } else {
        jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
        kk = 0;
        for (j = 0; j < *n; j++) {
            if (__real__(x[jx]) != 0.0 || __imag__(x[jx]) != 0.0) {
                double _Complex xconj = __real__(x[jx]) - __imag__(x[jx]) * 1.0i;
                temp = (*alpha) * xconj;
                ap[kk] = __real__(ap[kk]) + __real__(x[jx] * temp);
                ix = jx + *incx;
                for (i = j + 1; i < *n; i++) {
                    ap[kk + i - j] += x[ix] * temp;
                    ix += *incx;
                }
            }
            jx += *incx;
            kk += *n - j;
        }
    }
}
