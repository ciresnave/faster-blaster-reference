#include <blas_reference.h>
#include <math.h>

/*
 * ZLAQHB - Scale a complex Hermitian band matrix using row and column
 * scalings to bring the matrix closer to unit norm.
 */
LAPACK_KERNEL FBR_EXPORT void zlaqhb_(char *uplo, int *n, int *kd,
                                       double _Complex *ab, int *ldab,
                                       double *s, double *scond, double *amax,
                                       char *equed) {
    const int nv    = *n;
    const int kdv   = *kd;
    const int ldabv = *ldab;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    double thresh   = 0.1;

    if (*scond >= thresh && *amax >= 1e-300 && *amax <= 1e300) {
        equed[0] = 'N';
        return;
    }

    equed[0] = 'Y';

    if (upper) {
        for (int j = 0; j < nv; j++) {
            for (int i = (j - kdv > 0 ? j - kdv : 0); i <= j; i++) {
                int row = kdv + i - j;
                ab[(size_t)row * (size_t)ldabv + (size_t)j] *= s[i] * s[j];
            }
        }
        /* Make diagonal real */
        for (int j = 0; j < nv; j++) {
            ab[(size_t)kdv * (size_t)ldabv + (size_t)j] =
                (double _Complex)(creal(ab[(size_t)kdv * (size_t)ldabv + (size_t)j]) + 0.0 * _Complex_I);
        }
    } else {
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
                (double _Complex)(creal(ab[0 * (size_t)ldabv + (size_t)j]) + 0.0 * _Complex_I);
        }
    }
    (void)kdv;
}
