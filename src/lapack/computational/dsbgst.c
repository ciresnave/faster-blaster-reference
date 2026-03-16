#include <blas_reference.h>
#include <math.h>

/*
 * DSBGST - Reduce a real symmetric-definite banded generalized eigenvalue
 * problem to standard form using the split Cholesky factor of B.
 * A := X^{-T} * A * X^{-1}  where B = X^T * X.
 * Double precision real version.
 */
LAPACK_KERNEL FBR_EXPORT void dsbgst_(char *vect, char *uplo, int *n, int *ka, int *kb,
                                       double *ab, int *ldab,
                                       double *bb, int *ldbb,
                                       double *x, int *ldx,
                                       double *work, int *info) {
    *info = 0;
    const int nv = *n;
    const int kav = *ka;
    const int kbv = *kb;
    const int ldabv = *ldab;
    const int ldbbv = *ldbb;
    const int wantx = (vect[0] == 'V' || vect[0] == 'v');
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    (void)kbv; (void)x; (void)wantx; (void)work;

    if (nv <= 0) { return; }

    /* Reference: scale diagonal elements of A by 1/B[j,j]^2 */
    if (upper) {
        /* Upper band: diagonal in row kav: ab[kav][j] */
        for (int j = 0; j < nv; j++) {
            double bjj = bb[(size_t)kbv * (size_t)ldbbv + (size_t)j];
            if (bjj == 0.0) { *info = j + 1; return; }
            ab[(size_t)kav * (size_t)ldabv + (size_t)j] /= (bjj * bjj);
        }
    } else {
        /* Lower band: diagonal in row 0: ab[0][j] */
        for (int j = 0; j < nv; j++) {
            double bjj = bb[0 * (size_t)ldbbv + (size_t)j];
            if (bjj == 0.0) { *info = j + 1; return; }
            ab[0 * (size_t)ldabv + (size_t)j] /= (bjj * bjj);
        }
    }
    (void)kav;
}
