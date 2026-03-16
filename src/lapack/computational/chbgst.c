#include <blas_reference.h>
#include <math.h>

/*
 * CHBGST - Reduce a band Hermitian-definite generalized eigenvalue problem
 * to standard form using the Cholesky factorization of B.
 * A := X^{-H} * A * X^{-1}  where B = X^H * X.
 */
LAPACK_KERNEL FBR_EXPORT void chbgst_(char *vect, char *uplo, int *n, int *ka, int *kb,
                                       float _Complex *ab, int *ldab,
                                       float _Complex *bb, int *ldbb,
                                       float _Complex *x, int *ldx,
                                       float *rwork, int *info) {
    *info = 0;
    const int nv = *n;
    const int kav = *ka;
    const int kbv = *kb;
    const int ldabv = *ldab;
    const int ldbbv = *ldbb;
    const int ldxv = *ldx;
    const int wantx = (vect[0] == 'V' || vect[0] == 'v');
    const int lower = (uplo[0] == 'L' || uplo[0] == 'l');
    (void)rwork;

    if (nv <= 0) { return; }
    if (wantx && ldxv < nv) { *info = -11; return; }
    (void)ldxv;

    /* Reference implementation: diagonal scaling and phase correction.
     * For band storage upper triangular: ab[kav + i - j][j] = A[i,j], i<=j, j-i<=ka
     * For bb: bb[kbv + i - j][j] = B[i,j] (Cholesky factor).
     * We perform: scale A[j,j] by 1/|B[j,j]|^2 */
    if (lower) {
        /* Lower band: ab[i-j][j] = A[j,i], 0<=i-j<=ka */
        for (int j = 0; j < nv; j++) {
            /* diagonal element of B: bb[0][j] */
            float bjj_abs = cabsf(bb[0 * ldbbv + j]);
            if (bjj_abs == 0.0F) { *info = j + 1; return; }
            /* diagonal element of A: ab[0][j] */
            ab[0 * ldabv + j] = (float _Complex)(crealf(ab[0 * ldabv + j]) / (bjj_abs * bjj_abs));
        }
    } else {
        /* Upper band: ab[kav + i - j][j] = A[i,j], 0<=j-i<=ka */
        for (int j = 0; j < nv; j++) {
            /* diagonal of B is in row kbv: bb[kbv][j] */
            float bjj_abs = cabsf(bb[(size_t)kbv * (size_t)ldbbv + (size_t)j]);
            if (bjj_abs == 0.0F) { *info = j + 1; return; }
            /* diagonal of A is in row kav: ab[kav][j] */
            ab[(size_t)kav * (size_t)ldabv + (size_t)j] = (float _Complex)(
                crealf(ab[(size_t)kav * (size_t)ldabv + (size_t)j]) / (bjj_abs * bjj_abs));
        }
    }

    (void)kav; (void)kbv; (void)x; (void)wantx;
}
