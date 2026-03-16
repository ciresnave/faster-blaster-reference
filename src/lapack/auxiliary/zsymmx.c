#include <blas_reference.h>

/* zsymmx - double complex symmetric matrix multiply
 * C = alpha*A*B + beta*C  (side='L') or  C = alpha*B*A + beta*C  (side='R')
 * A is symmetric (upper or lower triangle used per uplo) */
LAPACK_AUX FBR_EXPORT void zsymmx_(char *side, char *uplo, int *m, int *n,
    double _Complex *alpha, double _Complex *a, int *lda,
    double _Complex *b, int *ldb,
    double _Complex *beta, double _Complex *c, int *ldc) {
    int mm = *m, nn = *n, la = *lda, lb = *ldb, lc = *ldc;
    double _Complex al = *alpha, be = *beta;
    int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    /* Scale C by beta */
    for (int j = 0; j < nn; j++) {
        for (int i = 0; i < mm; i++) c[i + j*lc] *= be;
    }
    if (mm == 0 || nn == 0) return;
    if (side[0] == 'L' || side[0] == 'l') {
        /* C += alpha * A * B, A is mm x mm symmetric */
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                double _Complex tmp = 0.0 + 0.0*_Complex_I;
                for (int k = 0; k < mm; k++) {
                    double _Complex aik = (upper ? (k >= i ? a[i + k*la] : a[k + i*la])
                                                 : (k <= i ? a[i + k*la] : a[k + i*la]));
                    tmp += aik * b[k + j*lb];
                }
                c[i + j*lc] += al * tmp;
            }
        }
    } else {
        /* C += alpha * B * A, A is nn x nn symmetric */
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                double _Complex tmp = 0.0 + 0.0*_Complex_I;
                for (int k = 0; k < nn; k++) {
                    double _Complex akj = (upper ? (j >= k ? a[k + j*la] : a[j + k*la])
                                                 : (j <= k ? a[k + j*la] : a[j + k*la]));
                    tmp += b[i + k*lb] * akj;
                }
                c[i + j*lc] += al * tmp;
            }
        }
    }
}