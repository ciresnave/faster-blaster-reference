/* zcher1 - Hermitian rank-1 update (complex double): A := alpha*x*conj(x)^T + A */
#include <fbr_export.h>

#include "../../../include/blas_attributes.h"
#include "../../../include/complex_math_builtins.h"

LAPACK_KERNEL FBR_EXPORT void zcher1_(char *uplo, int *n, double *alpha, double _Complex *x, int *incx,
                                      double _Complex *a, int *lda) {
    if (!alpha || !x || !a)
        return;

    int nn = *n;
    int inc = *incx;
    int lda_val = *lda;
    double alph = *alpha;

    if (nn <= 0 || alph == 0.0)
        return;

    int is_upper = (*uplo == 'U' || *uplo == 'u');

    for (int j = 0; j < nn; j++) {
        double _Complex temp = alph * conj(x[j * inc]);
        if (is_upper) {
            for (int i = 0; i <= j; i++) {
                a[i + j * lda_val] += x[i * inc] * temp;
            }
        } else {
            for (int i = j; i < nn; i++) {
                a[i + j * lda_val] += x[i * inc] * temp;
            }
        }
        __imag__(a[j + j * lda_val]) = 0.0;
    }
}
