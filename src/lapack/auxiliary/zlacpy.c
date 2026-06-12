/**
 * @file zlacpy.c
 * @brief ZLACPY - Copy a general complex matrix (double precision complex)
 *
 * Copies all or part of a two-dimensional complex matrix A to another matrix B.
 * uplo = 'U': upper triangle (including diagonal)
 * uplo = 'L': lower triangle (including diagonal)
 * otherwise: entire matrix
 */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlacpy_(const char *uplo, const int *m, const int *n, const double _Complex *a,
                                   const int *lda, double _Complex *b, const int *ldb) {
    int mm = *m, nn = *n, ldav = *lda, ldbv = *ldb;
    char up = *uplo;

    if (mm <= 0 || nn <= 0) return;

    if (up == 'U' || up == 'u') {
        for (int j = 0; j < nn; j++) {
            int rows = (j + 1 < mm) ? j + 1 : mm;
            for (int i = 0; i < rows; i++) {
                b[i + j * ldbv] = a[i + j * ldav];
            }
        }
    } else if (up == 'L' || up == 'l') {
        for (int j = 0; j < nn; j++) {
            for (int i = j; i < mm; i++) {
                b[i + j * ldbv] = a[i + j * ldav];
            }
        }
    } else {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                b[i + j * ldbv] = a[i + j * ldav];
            }
        }
    }
}
