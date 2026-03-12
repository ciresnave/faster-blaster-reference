#include <math.h>
#include <fbr_export.h>
#include "../../../include/complex_math_builtins.h"
/**
 * DPOTRF - Cholesky factorization of symmetric positive-definite matrix (double precision)
 * Row-major storage: element (row,col) at a[row*lda + col].
 */
FBR_EXPORT int dpotrf_ref(char uplo, int n, double *a, int lda) {
    if (uplo != 'L' && uplo != 'U') { return -1; }
    if (n < 0) { return -2; }
    if (lda < ((n > 1) ? n : 1)) { return -4; }
    if (n == 0) { return 0; }

    if (uplo == 'L') {
        for (int j = 0; j < n; j++) {
            double diag = a[(((long)j) * ((long)lda)) + j];
            for (int k = 0; k < j; k++) {
                double ljk = a[(((long)j) * ((long)lda)) + k];
                diag = diag - (ljk * ljk);
            }
            if (diag <= 0.0) { return j + 1; }
            double ljj = sqrt(diag);
            a[(((long)j) * ((long)lda)) + j] = ljj;
            for (int i = j + 1; i < n; i++) {
                double aij = a[(((long)i) * ((long)lda)) + j];
                for (int k = 0; k < j; k++) {
                    double lik = a[(((long)i) * ((long)lda)) + k];
                    double ljk = a[(((long)j) * ((long)lda)) + k];
                    aij = aij - (lik * ljk);
                }
                a[(((long)i) * ((long)lda)) + j] = aij / ljj;
            }
        }
    } else {
        for (int j = 0; j < n; j++) {
            double diag = a[(((long)j) * ((long)lda)) + j];
            for (int k = 0; k < j; k++) {
                double ukj = a[(((long)k) * ((long)lda)) + j];
                diag = diag - (ukj * ukj);
            }
            if (diag <= 0.0) { return j + 1; }
            double ujj = sqrt(diag);
            a[(((long)j) * ((long)lda)) + j] = ujj;
            for (int i = j + 1; i < n; i++) {
                double aji = a[(((long)j) * ((long)lda)) + i];
                for (int k = 0; k < j; k++) {
                    double ukj = a[(((long)k) * ((long)lda)) + j];
                    double uki = a[(((long)k) * ((long)lda)) + i];
                    aji = aji - (ukj * uki);
                }
                a[(((long)j) * ((long)lda)) + i] = aji / ujj;
            }
        }
    }
    return 0;
}
