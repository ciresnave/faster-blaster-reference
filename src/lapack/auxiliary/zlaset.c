/**
 * @file zlaset.c
 * @brief ZLASET - LAPACK auxiliary operation
 */
#include "../../../include/complex_math_builtins.h"

#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void zlaset_(char *uplo, int *m, int *n, double _Complex *alpha, double _Complex *beta, double _Complex *a, int *lda) {
    int mm = *m, nn = *n, ldav = *lda;
    double _Complex alph = *alpha, bet = *beta;
    char up = *uplo;

    if (up == 'U' || up == 'u') {
        for (int j = 1; j < nn; j++) {
            for (int i = 0; i < j && i < mm; i++) {
                a[i + j * ldav] = alph;
            }
}
}
}
