#include <string.h>

/**
 * DTRTRS - Solve triangular system T*X = B (double precision)
 */
int dtrtrs_ref(const char *uplo, const char *trans, const char *diag, int n, int nrhs, const double *a, int lda,
               double *b, int ldb) {
    if (n < 0 || nrhs < 0)
        return -4;
    if (lda < ((n > 1) ? n : 1))
        return -6;
    if (ldb < ((n > 1) ? n : 1))
        return -8;

    if (*diag == 'N') {
        for (int i = 0; i < n; i++) {
            if (a[i + (((long)i) * ((long)lda))] == 0.0) {
                return i + 1;
            }
        }
    }

    for (int k = 0; k < nrhs; k++) {
        if (*uplo == 'U') {
            if (*trans == 'N') {
                for (int i = n - 1; i >= 0; i--) {
                    double sum = b[i + (((long)k) * ((long)ldb))];
                    for (int j = i + 1; j < n; j++) {
                        sum = sum - (a[i + (((long)j) * ((long)lda))] * b[j + (((long)k) * ((long)ldb))]);
                    }

                    double aii = a[i + (((long)i) * ((long)lda))];
                    if (*diag == 'U') {
                        b[i + (((long)k) * ((long)ldb))] = sum;
                    } else {
                        if (aii == 0.0)
                            return i + 1;
                        b[i + (((long)k) * ((long)ldb))] = sum / aii;
                    }
                }
            } else {
                for (int i = 0; i < n; i++) {
                    double sum = b[i + (((long)k) * ((long)ldb))];
                    for (int j = 0; j < i; j++) {
                        sum = sum - (a[j + (((long)i) * ((long)lda))] * b[j + (((long)k) * ((long)ldb))]);
                    }

                    double aii = a[i + (((long)i) * ((long)lda))];
                    if (*diag == 'U') {
                        b[i + (((long)k) * ((long)ldb))] = sum;
                    } else {
                        if (aii == 0.0)
                            return i + 1;
                        b[i + (((long)k) * ((long)ldb))] = sum / aii;
                    }
                }
            }
        } else {
            if (*trans == 'N') {
                for (int i = 0; i < n; i++) {
                    double sum = b[i + (((long)k) * ((long)ldb))];
                    for (int j = 0; j < i; j++) {
                        sum = sum - (a[i + (((long)j) * ((long)lda))] * b[j + (((long)k) * ((long)ldb))]);
                    }

                    double aii = a[i + (((long)i) * ((long)lda))];
                    if (*diag == 'U') {
                        b[i + (((long)k) * ((long)ldb))] = sum;
                    } else {
                        if (aii == 0.0)
                            return i + 1;
                        b[i + (((long)k) * ((long)ldb))] = sum / aii;
                    }
                }
            } else {
                for (int i = n - 1; i >= 0; i--) {
                    double sum = b[i + (((long)k) * ((long)ldb))];
                    for (int j = i + 1; j < n; j++) {
                        sum = sum - (a[j + (((long)i) * ((long)lda))] * b[j + (((long)k) * ((long)ldb))]);
                    }

                    double aii = a[i + (((long)i) * ((long)lda))];
                    if (*diag == 'U') {
                        b[i + (((long)k) * ((long)ldb))] = sum;
                    } else {
                        if (aii == 0.0)
                            return i + 1;
                        b[i + (((long)k) * ((long)ldb))] = sum / aii;
                    }
                }
            }
        }
    }

    return 0;
}

