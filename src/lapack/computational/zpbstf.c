#include <blas_reference.h>
#include <math.h>

/* ZPBSTF - Split Cholesky factorization of a double complex band PD matrix. */
LAPACK_KERNEL FBR_EXPORT void zpbstf_(char *uplo, int *n, int *kd,
                                       double _Complex *ab, int *ldab, int *info) {
    const int nv    = *n;
    const int kdv   = *kd;
    const int ldabv = *ldab;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    *info = 0;

    if (upper) {
        /* Upper band: diagonal at row kd */
        for (int j = 0; j < nv; j++) {
            double _Complex *diag = ab + (size_t)j * (size_t)ldabv + (size_t)kdv;
            double djj = creal(*diag);
            if (djj <= 0.0) { *info = j + 1; return; }
            *diag = sqrt(djj) + 0.0 * _Complex_I;
            double inv = 1.0 / sqrt(djj);
            int klen = (kdv < nv - j - 1) ? kdv : nv - j - 1;
            for (int l = 1; l <= klen; l++) {
                ab[(size_t)j * (size_t)ldabv + (size_t)(kdv - l)] =
                    conj(ab[(size_t)j * (size_t)ldabv + (size_t)(kdv + l)]) * inv;
            }
        }
    } else {
        /* Lower band: diagonal at row 0 */
        for (int j = 0; j < nv; j++) {
            double djj = creal(ab[(size_t)j * (size_t)ldabv]);
            if (djj <= 0.0) { *info = j + 1; return; }
            ab[(size_t)j * (size_t)ldabv] = sqrt(djj) + 0.0 * _Complex_I;
            double inv = 1.0 / sqrt(djj);
            int klen = (kdv < nv - j - 1) ? kdv : nv - j - 1;
            for (int l = 1; l <= klen; l++) {
                ab[(size_t)j * (size_t)ldabv + (size_t)l] *= inv;
            }
        }
    }
    (void)kdv;
}
