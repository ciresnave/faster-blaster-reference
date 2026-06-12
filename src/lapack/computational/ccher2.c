/* ccher2 - Hermitian rank-2 update (complex single). */
#include <fbr_export.h>

#include "../../../include/blas_attributes.h"
#include "../../../include/complex_math_builtins.h"

LAPACK_KERNEL FBR_EXPORT void ccher2_(char *uplo, int *n, float _Complex *alpha, float _Complex *x, int *incx,
                                      float _Complex *y, int *incy, float _Complex *a, int *lda) {
    if (!alpha || !x || !y || !a)
        return;

    int nn = *n;
    int incx_val = *incx;
    int incy_val = *incy;
    int lda_val = *lda;
    float _Complex alph = *alpha;

    if (nn <= 0 || ((__real__(alph) == 0.0F) && (__imag__(alph) == 0.0F)))
        return;

    int is_upper = (*uplo == 'U' || *uplo == 'u');

    for (int j = 0; j < nn; j++) {
        float _Complex temp1 = alph * conjf(y[j * incy_val]);
        float _Complex temp2 = conjf(alph) * conjf(x[j * incx_val]);
        if (is_upper) {
            for (int i = 0; i <= j; i++) {
                a[i + (j * lda_val)] += x[i * incx_val] * temp1 + y[i * incy_val] * temp2;
            }
        } else {
            for (int i = j; i < nn; i++) {
                a[i + (j * lda_val)] += x[i * incx_val] * temp1 + y[i * incy_val] * temp2;
            }
        }
        __imag__(a[j + (j * lda_val)]) = 0.0F;
    }
}
