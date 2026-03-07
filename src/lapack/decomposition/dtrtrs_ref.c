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
            if (a[(((long)i) * ((long)lda)) + ((long)i)] == 0.0) {
                return i + 1;
            }
        }
    }

    for (int k = 0; k < nrhs; k++) {
        if (*uplo == 'U') {
            if (*trans == 'N') {
                for (int i = n - 1; i >= 0; i--) {
                    double sum = b[(((long)i) * ((long)ldb)) + ((long)k)];
                    for (int j = i + 1; j < n; j++) {
                        sum = sum - (a[(((long)i) * ((long)lda)) + ((long)j)] * b[(((long)j) * ((long)ldb)) + ((long)k)]);
                    }

                    double aii = a[(((long)i) * ((long)lda)) + ((long)i)];
                    if (*diag == 'U') {
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum;
                    } else {
                        if (aii == 0.0)
                            return i + 1;
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum / aii;
                    }
                }
            } else {
                for (int i = 0; i < n; i++) {
                    double sum = b[(((long)i) * ((long)ldb)) + ((long)k)];
                    for (int j = 0; j < i; j++) {
                        sum = sum - (a[(((long)j) * ((long)lda)) + ((long)i)] * b[(((long)j) * ((long)ldb)) + ((long)k)]);
                    }

                    double aii = a[(((long)i) * ((long)lda)) + ((long)i)];
                    if (*diag == 'U') {
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum;
                    } else {
                        if (aii == 0.0)
                            return i + 1;
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum / aii;
                    }
                }
            }
        } else {
            if (*trans == 'N') {
                for (int i = 0; i < n; i++) {
                    double sum = b[(((long)i) * ((long)ldb)) + ((long)k)];
                    for (int j = 0; j < i; j++) {
                        sum = sum - (a[(((long)i) * ((long)lda)) + ((long)j)] * b[(((long)j) * ((long)ldb)) + ((long)k)]);
                    }

                    double aii = a[(((long)i) * ((long)lda)) + ((long)i)];
                    if (*diag == 'U') {
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum;
                    } else {
                        if (aii == 0.0)
                            return i + 1;
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum / aii;
                    }
                }
            } else {
                for (int i = n - 1; i >= 0; i--) {
                    double sum = b[(((long)i) * ((long)ldb)) + ((long)k)];
                    for (int j = i + 1; j < n; j++) {
                        sum = sum - (a[(((long)j) * ((long)lda)) + ((long)i)] * b[(((long)j) * ((long)ldb)) + ((long)k)]);
                    }

                    double aii = a[(((long)i) * ((long)lda)) + ((long)i)];
                    if (*diag == 'U') {
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum;
                    } else {
                        if (aii == 0.0)
                            return i + 1;
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum / aii;
                    }
                }
            }
        }
    }

    return 0;
}

