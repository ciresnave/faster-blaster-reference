#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/* chpr - Hermitian packed rank-1 update (complex single) */
BLAS_L2_KERNEL
void chpr_(char *uplo, int *n, float *alpha, float_complex *x, int *incx, float_complex *ap) {
    int i, j, ix, jx, kk;
    float_complex temp;
    int upper = (*uplo == 'U' || *uplo == 'u');
    if (*n == 0 || *alpha == 0.0f)
        return;
    if (upper) {
        jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
        kk = 0;
        for (j = 0; j < *n; j++) {
            if (__real__(x[jx]) != 0.0f || __imag__(x[jx]) != 0.0f) {
                temp = (*alpha) * (__real__(x[jx]) - __imag__(x[jx]) * 1.0fi);
                ix = (*incx > 0) ? 0 : (1 - *n) * (*incx);
                for (i = 0; i <= j; i++) {
                    ap[kk + i] += x[ix] * temp;
                    ix += *incx;
                }
                ap[kk + j] = __real__(ap[kk + j]) + 0.0f * 1.0fi;
            }
            jx += *incx;
            kk += j + 1;
        }
    } else {
        jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
        kk = 0;
        for (j = 0; j < *n; j++) {
            if (__real__(x[jx]) != 0.0f || __imag__(x[jx]) != 0.0f) {
                temp = (*alpha) * (__real__(x[jx]) - __imag__(x[jx]) * 1.0fi);
                ap[kk] = __real__(ap[kk]) + __real__(x[jx] * temp) + 0.0f * 1.0fi;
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
