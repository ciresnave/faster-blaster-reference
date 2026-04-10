#include <blas_reference.h>
#include <string.h>

LAPACK_AUX FBR_EXPORT void slacpy_(const char *uplo, const int *m, const int *n, const float *a, const int *lda,
                                   float *b, const int *ldb) {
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
            for (int i = 0; i <= j && i < mm; i++) {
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
            memcpy(&b[j * ldbv], &a[j * ldav], (size_t)mm * sizeof(float));
        }
    }
}

LAPACK_AUX FBR_EXPORT void dlacpy_(const char *uplo, const int *m, const int *n, const double *a, const int *lda,
                                   double *b, const int *ldb) {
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
            for (int i = 0; i <= j && i < mm; i++) {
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
            memcpy(&b[j * ldbv], &a[j * ldav], (size_t)mm * sizeof(double));
        }
    }
}
