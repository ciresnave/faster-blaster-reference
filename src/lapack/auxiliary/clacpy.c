/* Copy a general matrix */
#include "blas_complex.h"
#include <blas_reference.h>
#include <string.h>

LAPACK_AUX FBR_EXPORT void clacpy_(char *uplo, int *m, int *n, float_complex *a, int *lda, float_complex *b, int *ldb) {
    if (*uplo == 'U' || *uplo == 'u') {
        for (int j = 0; j < *n; j++)
            for (int i = 0; i < (j + 1 < *m ? j + 1 : *m); i++)
                b[i + j * (*ldb)] = a[i + j * (*lda)];
    } else if (*uplo == 'L' || *uplo == 'l') {
        for (int j = 0; j < *n; j++)
            for (int i = j; i < *m; i++)
                b[i + j * (*ldb)] = a[i + j * (*lda)];
    } else {
        memcpy(b, a, (*m) * (*n) * sizeof(float_complex));
    }
}

/* clacpy: no-underscore C alias for Fortran-convention clacpy_ */
FBR_EXPORT void clacpy(char *uplo, int *m, int *n, float_complex *a, int *lda, float_complex *b, int *ldb) {
    clacpy_(uplo, m, n, a, lda, b, ldb);
}
