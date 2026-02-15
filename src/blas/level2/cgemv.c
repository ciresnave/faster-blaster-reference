#include "../../../include/blas_attributes.h"
#include "blas_complex.h"
#include <complex.h>
/* cgemv - General matrix-vector multiply (complex single) */
BLAS_L2_KERNEL
void cgemv_(char *trans, int *m, int *n, float_complex *alpha, float_complex *a, int *lda, float_complex *x, int *incx,
            float_complex *beta, float_complex *y, int *incy) {
    int i, j, lenx, leny, kx, ky, jx, jy, ix, iy;
    float_complex temp;
    int do_conj = (*trans == 'C' || *trans == 'c');
    int do_trans = (*trans == 'T' || *trans == 't' || do_conj);
    if (*m == 0 || *n == 0)
        return;
    if (__real__(*alpha) == 0.0f && __imag__(*alpha) == 0.0f && __real__(*beta) == 1.0f && __imag__(*beta) == 0.0f)
        return;
    lenx = do_trans ? *m : *n;
    leny = do_trans ? *n : *m;
    if (__real__(*beta) != 1.0f || __imag__(*beta) != 0.0f) {
        iy = (*incy > 0) ? 0 : (1 - leny) * (*incy);
        for (i = 0; i < leny; i++) {
            y[iy] *= (*beta);
            iy += *incy;
        }
    }
    if (__real__(*alpha) == 0.0f && __imag__(*alpha) == 0.0f)
        return;
    if (!do_trans) { /* y := alpha*A*x + y */
        jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
        iy = (*incy > 0) ? 0 : (1 - *m) * (*incy);
        for (j = 0; j < *n; j++) {
            temp = (*alpha) * x[jx];
            for (i = 0; i < *m; i++) {
                y[iy + i * (*incy)] += temp * a[i + j * (*lda)];
            }
            jx += *incx;
        }
    } else { /* y := alpha*A**T*x + y or y := alpha*A**H*x + y */
        jy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
        ix = (*incx > 0) ? 0 : (1 - *m) * (*incx);
        for (j = 0; j < *n; j++) {
            temp = (0.0f + 1.0fi * 0.0f);
            if (do_conj) {
                for (i = 0; i < *m; i++)
                    temp += (__real__(a[i + j * (*lda)]) - __imag__(a[i + j * (*lda)]) * 1.0fi) * x[ix + i * (*incx)];
            } else {
                for (i = 0; i < *m; i++)
                    temp += a[i + j * (*lda)] * x[ix + i * (*incx)];
            }
            y[jy] += (*alpha) * temp;
            jy += *incy;
        }
    }
}
