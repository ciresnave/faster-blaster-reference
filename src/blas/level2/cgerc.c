#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/* cgerc - Rank-1 update conjugated (complex single) */
BLAS_L2_KERNEL
void cgerc_(int *m, int *n, float_complex *alpha, float_complex *x, int *incx, float_complex *y, int *incy,
            float_complex *a, int *lda) {
    int i, j, ix, jy;
    float_complex temp;
    if (*m == 0 || *n == 0)
        return;
    if (__real__(*alpha) == 0.0f && __imag__(*alpha) == 0.0f)
        return;
    jy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
    for (j = 0; j < *n; j++) {
        if (__real__(y[jy]) != 0.0f || __imag__(y[jy]) != 0.0f) {
            temp = (*alpha) * (__real__(y[jy]) - __imag__(y[jy]) * 1.0fi);
            ix = (*incx > 0) ? 0 : (1 - *m) * (*incx);
            for (i = 0; i < *m; i++) {
                a[i + j * (*lda)] += x[ix] * temp;
                ix += *incx;
            }
        }
        jy += *incy;
    }
}
