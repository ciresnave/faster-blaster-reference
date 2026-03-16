#include <blas_reference.h>
#include <math.h>

/*
 * CLAQHB - Scale a complex Hermitian band matrix using row and column
 * scalings to bring the matrix closer to unit norm.
 * If SCOND > THRESH, no scaling is applied.
 */
LAPACK_KERNEL FBR_EXPORT void claqhb_(char *uplo, int *n, int *kd,
                                       float _Complex *ab, int *ldab,
                                       float *s, float *scond, float *amax,
                                       char *equed) {
    const int nv = *n;
    const int kdv = *kd;
    const int ldabv = *ldab;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    float thresh = 0.1F;

    /* If scond >= thresh, no need to scale */
    if (*scond >= thresh && *amax >= 1e-30F && *amax <= 1e30F) {
        equed[0] = 'N';
        return;
    }

    equed[0] = 'Y';

    if (upper) {
        /* Upper band: ab[kd + i - j][j] = A[i,j], 0 <= j-i <= kd */
        for (int j = 0; j < nv; j++) {
            for (int i = (j - kdv > 0 ? j - kdv : 0); i <= j; i++) {
                int row = kdv + i - j;
                ab[(size_t)row * (size_t)ldabv + (size_t)j] *= s[i] * s[j];
            }
        }
        /* Make diagonal real */
        for (int j = 0; j < nv; j++) {
            ab[(size_t)kdv * (size_t)ldabv + (size_t)j] =
                (float _Complex)(crealf(ab[(size_t)kdv * (size_t)ldabv + (size_t)j]) + 0.0F * _Complex_I);
        }
    } else {
        /* Lower band: ab[i-j][j] = A[i,j], 0 <= i-j <= kd */
        for (int j = 0; j < nv; j++) {
            int iend = (j + kdv < nv ? j + kdv : nv - 1);
            for (int i = j; i <= iend; i++) {
                int row = i - j;
                ab[(size_t)row * (size_t)ldabv + (size_t)j] *= s[i] * s[j];
            }
        }
        /* Make diagonal real */
        for (int j = 0; j < nv; j++) {
            ab[0 * (size_t)ldabv + (size_t)j] =
                (float _Complex)(crealf(ab[0 * (size_t)ldabv + (size_t)j]) + 0.0F * _Complex_I);
        }
    }
    (void)kdv;
}
