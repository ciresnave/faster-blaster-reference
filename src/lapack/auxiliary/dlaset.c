#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlaset_(const char *uplo, const int *m, const int *n, const double *alpha,
                                   const double *beta, double *a, const int *lda) {
    int mm = *m, nn = *n, ldav = *lda;
    double alph = *alpha, bet = *beta;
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
