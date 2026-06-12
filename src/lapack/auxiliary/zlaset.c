/**
 * @file zlaset.c
 * @brief ZLASET - Initialize a complex matrix to given constants
 *
 * Sets off-diagonal elements to alpha and diagonal elements to beta.
 * uplo='U': upper triangle off-diagonal + diagonal
 * uplo='L': lower triangle off-diagonal + diagonal
 * otherwise: entire matrix off-diagonal + diagonal
 */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlaset_(const char *uplo, const int *m, const int *n, const double _Complex *alpha,
                                   const double _Complex *beta, double _Complex *a, const int *lda) {
    int mm = *m;
    int nn = *n;
    int ldav = *lda;
    double _Complex alph = *alpha;
    double _Complex bet = *beta;
    char up = *uplo;

    if (mm <= 0 || nn <= 0) {
        return;
    }

    if (up == 'U' || up == 'u') {
        for (int j = 1; j < nn; j++) {
            for (int i = 0; i < j && i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    } else if (up == 'L' || up == 'l') {
        for (int j = 0; j < nn; j++) {
            for (int i = j + 1; i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    } else {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    }

    for (int i = 0; i < mm && i < nn; i++) {
        a[i + i * ldav] = bet;
    }
}
