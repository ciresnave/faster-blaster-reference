/* cdgmm - Diagonal matrix multiply
 * side='L': C[i,j] = X[i] * A[i,j]
 * side='R': C[i,j] = A[i,j] * X[j] */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void cdgmm_(char *side, int *m, int *n,
    float _Complex *a, int *lda,
    float _Complex *x, int *incx,
    float _Complex *c, int *ldc) {
    int mm = *m, nn = *n, la = *lda, lc = *ldc, ix = *incx;
    if (mm <= 0 || nn <= 0) return;
    if (side[0] == 'L' || side[0] == 'l') {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                c[i + j*lc] = x[i*ix] * a[i + j*la];
            }
        }
    } else {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                c[i + j*lc] = a[i + j*la] * x[j*ix];
            }
        }
    }
}

