/**
 * @file claset.c
 * @brief CLASET - Initialize a complex matrix to given constants
 *
 * Sets off-diagonal elements to alpha and diagonal elements to beta.
 * uplo='U': upper triangle off-diagonal + diagonal
 * uplo='L': lower triangle off-diagonal + diagonal
 * otherwise: entire matrix off-diagonal + diagonal
 */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void claset_(const char *uplo, const int *m, const int *n, const float _Complex *alpha,
                                   const float _Complex *beta, float _Complex *a, const int *lda) {
    int mm = *m, nn = *n, ldav = *lda;
    float _Complex alph = *alpha, bet = *beta;
    char up = *uplo;

    if (mm <= 0 || nn <= 0) return;

    if (up == 'U' || up == 'u') {
        /* Set upper triangle off-diagonal to alpha */
        for (int j = 1; j < nn; j++) {
            for (int i = 0; i < j && i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    } else if (up == 'L' || up == 'l') {
        /* Set lower triangle off-diagonal to alpha */
        for (int j = 0; j < nn; j++) {
            for (int i = j + 1; i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    } else {
        /* Set entire matrix to alpha */
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    }
    /* Set diagonal to beta */
    int diag_len = mm < nn ? mm : nn;
    for (int i = 0; i < diag_len; i++) {
        a[i + i * ldav] = bet;
    }
}
