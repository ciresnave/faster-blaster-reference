/* zcher2 - Hermitian rank-2 update (complex double). */
#include <fbr_export.h>

#include "../../../include/blas_attributes.h"
#include "../../../include/complex_math_builtins.h"

LAPACK_KERNEL FBR_EXPORT void zcher2_(char *uplo, int *n, double _Complex *alpha, double _Complex *x, int *incx,
                                      double _Complex *y, int *incy, double _Complex *a, int *lda) {
    if (!alpha || !x || !y || !a)
        return;

    int nn = *n;
    int incx_val = *incx;
    int incy_val = *incy;
    int lda_val = *lda;
    double _Complex alph = *alpha;

    if (nn <= 0 || ((__real__(alph) == 0.0) && (__imag__(alph) == 0.0)))
        return;

    int is_upper = (*uplo == 'U' || *uplo == 'u');

    for (int j = 0; j < nn; j++) {
        double _Complex temp1 = alph * conj(y[j * incy_val]);
        double _Complex temp2 = conj(alph) * conj(x[j * incx_val]);
        if (is_upper) {
            for (int i = 0; i <= j; i++) {
                a[i + (j * lda_val)] += x[i * incx_val] * temp1 + y[i * incy_val] * temp2;
            }
        } else {
            for (int i = j; i < nn; i++) {
                a[i + (j * lda_val)] += x[i * incx_val] * temp1 + y[i * incy_val] * temp2;
            }
        }
        __imag__(a[j + (j * lda_val)]) = 0.0;
    }
}
