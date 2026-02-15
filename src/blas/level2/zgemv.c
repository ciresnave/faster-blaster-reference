#include "../../../include/blas_attributes.h"
#include "blas_complex.h"
#include <complex.h>
/* zgemv - General matrix-vector multiply (complex double) */
BLAS_L2_KERNEL
void zgemv_(char *trans, int *m, int *n, double_complex *alpha, double_complex *a, int *lda, double_complex *x,
            int *incx, double_complex *beta, double_complex *y, int *incy) {
    int i, j, lenx, leny, kx, ky, jx, jy, ix, iy;
    double_complex temp;
    int do_conj = (*trans == 'C' || *trans == 'c');
    int do_trans = (*trans == 'T' || *trans == 't' || do_conj);
    if (*m == 0 || *n == 0)
        return;
    if (__real__(*alpha) == 0.0 && __imag__(*alpha) == 0.0 && __real__(*beta) == 1.0 && __imag__(*beta) == 0.0)
        return;
    lenx = do_trans ? *m : *n;
    leny = do_trans ? *n : *m;
    if (__real__(*beta) != 1.0 || __imag__(*beta) != 0.0) {
        iy = (*incy > 0) ? 0 : (1 - leny) * (*incy);
        for (i = 0; i < leny; i++) {
            y[iy] *= (*beta);
            iy += *incy;
        }
    }
    if (__real__(*alpha) == 0.0 && __imag__(*alpha) == 0.0)
        return;
    if (!do_trans) {
        jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
        iy = (*incy > 0) ? 0 : (1 - *m) * (*incy);
        for (j = 0; j < *n; j++) {
            temp = (*alpha) * x[jx];
            for (i = 0; i < *m; i++) {
                y[iy + i * (*incy)] += temp * a[i + j * (*lda)];
            }
            jx += *incx;
        }
    } else {
        jy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
        ix = (*incx > 0) ? 0 : (1 - *m) * (*incx);
        for (j = 0; j < *n; j++) {
            temp = (0.0 + 1.0i * 0.0);
            if (do_conj) {
                for (i = 0; i < *m; i++)
                    temp += (__real__(a[i + j * (*lda)]) - __imag__(a[i + j * (*lda)]) * 1.0i) * x[ix + i * (*incx)];
            } else {
                for (i = 0; i < *m; i++)
                    temp += a[i + j * (*lda)] * x[ix + i * (*incx)];
            }
            y[jy] += (*alpha) * temp;
            jy += *incy;
        }
    }
}
