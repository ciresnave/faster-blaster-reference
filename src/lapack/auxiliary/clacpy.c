/* Copy a general matrix */
#include "blas_complex.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void clacpy_(const char *uplo, const int *m, const int *n, const float_complex *a, const int *lda,
                                   float_complex *b, const int *ldb) {
    int mm = *m;
    int nn = *n;
    int ldav = *lda;
    int ldbv = *ldb;
    char up = *uplo;

    if (mm <= 0 || nn <= 0) {
        return;
    }

    if (up == 'U' || up == 'u') {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm && i <= j; i++) {
                b[i + (j * ldbv)] = a[i + (j * ldav)];
            }
        }
    } else if (up == 'L' || up == 'l') {
        for (int j = 0; j < nn; j++) {
            for (int i = j; i < mm; i++) {
                b[i + (j * ldbv)] = a[i + (j * ldav)];
            }
        }
    } else {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                b[i + (j * ldbv)] = a[i + (j * ldav)];
            }
        }
    }
}
