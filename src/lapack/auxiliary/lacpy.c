#include <blas_reference.h>
#include <string.h>

LAPACK_AUX FBR_EXPORT void slacpy_(const char *uplo, const int *m, const int *n, const float *A, const int *lda, float *B,
                        const int *ldb) {
    {
        if (*m <= 0 || *n <= 0)
            return;

        if (*uplo == 'U' || *uplo == 'u') {
            {
                for (int j = 0; j < *n; j++)
                    for (int i = 0; i <= j && i < *m; i++)
                        B[i + j * *ldb] = A[i + j * *lda];
            }
        } else if (*uplo == 'L' || *uplo == 'l') {
            {
                for (int j = 0; j < *n; j++)
                    for (int i = j; i < *m; i++)
                        B[i + j * *ldb] = A[i + j * *lda];
            }
        } else {
            {
                for (int j = 0; j < *n; j++)
                    memcpy(&B[j * *ldb], &A[j * *lda], *m * sizeof(float));
            }
        }
    }
}

LAPACK_AUX FBR_EXPORT void dlacpy_(const char *uplo, const int *m, const int *n, const double *A, const int *lda, double *B,
                        const int *ldb) {
    {
        if (*m <= 0 || *n <= 0)
            return;

        if (*uplo == 'U' || *uplo == 'u') {
            {
                for (int j = 0; j < *n; j++)
                    for (int i = 0; i <= j && i < *m; i++)
                        B[i + j * *ldb] = A[i + j * *lda];
            }
        } else if (*uplo == 'L' || *uplo == 'l') {
            {
                for (int j = 0; j < *n; j++)
                    for (int i = j; i < *m; i++)
                        B[i + j * *ldb] = A[i + j * *lda];
            }
        } else {
            {
                for (int j = 0; j < *n; j++)
                    memcpy(&B[j * *ldb], &A[j * *lda], *m * sizeof(double));
            }
        }
    }
}

/* dlacpy: no-underscore C alias for Fortran-convention dlacpy_ */
FBR_EXPORT void dlacpy(const char *uplo, const int *m, const int *n, const double *A, const int *lda, double *B,
                        const int *ldb) {
    dlacpy_(uplo, m, n, A, lda, B, ldb);
}

/* slacpy: no-underscore C alias for Fortran-convention slacpy_ */
FBR_EXPORT void slacpy(const char *uplo, const int *m, const int *n, const float *A, const int *lda, float *B,
                        const int *ldb) {
    slacpy_(uplo, m, n, A, lda, B, ldb);
}
