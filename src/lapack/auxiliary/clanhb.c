/* clanhb - Matrix norm of a Hermitian banded matrix (complex single precision) */
#include <blas_reference.h>
#include <ctype.h>

/*
 * Computes the value of the one norm, Frobenius norm, infinity norm, or the
 * element of largest absolute value of a complex Hermitian band matrix.
 *
 * norm: 'M'=max-abs, '1'/'O'=1-norm, 'I'=inf-norm, 'F'/'E'=Frobenius
 * uplo: 'U' upper triangular stored, 'L' lower triangular stored
 * n:    order of the matrix
 * k:    number of super/sub diagonals (bandwidth above/below diagonal)
 * ab:   band storage array, dimension (ldab, n)
 *       Upper: AB[k+i-j, j] = A(i,j) for max(0,j-k) <= i <= j
 *       Lower: AB[i-j,   j] = A(i,j) for j <= i <= min(n-1,j+k)
 * ldab: leading dimension of ab (>= k+1)
 * work: workspace of size n (used for 1/I norm)
 */
LAPACK_AUX FBR_EXPORT float clanhb_(const char *norm, const char *uplo, const int *n, const int *k,
                                    const float _Complex *ab, const int *ldab, float *work) {
    int nn = *n, kk = *k, ld = *ldab;
    float value = 0.0F;
    char norm_type = (char)toupper((unsigned char)norm[0]);
    int upper = (*uplo == 'U' || *uplo == 'u');

    if (nn == 0)
        return 0.0F;

    if (norm_type == 'M') {
        /* Max absolute element in stored triangle */
        if (upper) {
            for (int j = 0; j < nn; j++) {
                int imin = (j - kk > 0) ? j - kk : 0;
                for (int i = imin; i <= j; i++) {
                    int index = (kk + i - j) + ((long)j * ld);
                    float mag = (i == j) ? fabsf(crealf(ab[index])) : cabsf(ab[index]);
                    if (mag > value) value = mag;
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                int imax = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j; i <= imax; i++) {
                    int index = (i - j) + ((long)j * ld);
                    float mag = (i == j) ? fabsf(crealf(ab[index])) : cabsf(ab[index]);
                    if (mag > value) value = mag;
                }
            }
        }
    } else if (norm_type == 'O' || norm_type == '1' || norm_type == 'I') {
        /* 1-norm = I-norm for Hermitian. Accumulate row sums. */
        for (int i = 0; i < nn; i++)
            work[i] = 0.0F;

        if (upper) {
            for (int j = 0; j < nn; j++) {
                int imin = (j - kk > 0) ? j - kk : 0;
                /* diagonal */
                float diag = fabsf(crealf(ab[kk + ((long)j * ld)]));
                work[j] += diag;
                /* off-diagonal (upper triangle row i < j) */
                for (int i = imin; i < j; i++) {
                    float mag = cabsf(ab[(kk + i - j) + (long)j * ld]);
                    work[i] += mag;
                    work[j] += mag;
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                int imax = (j + kk < nn - 1) ? j + kk : nn - 1;
                /* diagonal (AB[0,j] in lower storage) */
                float diag = fabsf(crealf(ab[(long)j * ld]));
                work[j] += diag;
                /* off-diagonal (lower triangle row i > j) */
                for (int i = j + 1; i <= imax; i++) {
                    float mag = cabsf(ab[(i - j) + (long)j * ld]);
                    work[i] += mag;
                    work[j] += mag;
                }
            }
        }

        for (int i = 0; i < nn; i++) {
            if (work[i] > value) value = work[i];
        }
    } else if (norm_type == 'F' || norm_type == 'E') {
        /* Frobenius norm: sqrt(sum |a_ij|^2), counting off-diag twice */
        float scale = 0.0F, sumsq = 1.0F;

        /* Helper to accumulate one value into (scale, sumsq) */
#define _UPDATE_SS(val)                                                                                                \
    do {                                                                                                               \
        float _v = (val);                                                                                              \
        if (_v != 0.0F) {                                                                                              \
            if (scale < _v) {                                                                                          \
                sumsq = 1.0F + (sumsq * (scale / _v) * (scale / _v));                                                  \
                scale = _v;                                                                                            \
            } else {                                                                                                   \
                sumsq += (_v / scale) * (_v / scale);                                                                  \
            }                                                                                                          \
        }                                                                                                              \
    } while (0)

        if (upper) {
            for (int j = 0; j < nn; j++) {
                /* diagonal */
                _UPDATE_SS(fabsf(crealf(ab[kk + ((long)j * ld)])));
                /* off-diagonal: count twice for Hermitian */
                int imin = (j - kk > 0) ? j - kk : 0;
                for (int i = imin; i < j; i++) {
                    float mag = cabsf(ab[(kk + i - j) + ((long)j * ld)]);
                    if (mag != 0.0F) {
                        if (scale < mag) {
                            sumsq = 2.0F + (sumsq * (scale / mag) * (scale / mag));
                            scale = mag;
                        } else {
                            sumsq += 2.0F * (mag / scale) * (mag / scale);
                        }
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                /* diagonal */
                _UPDATE_SS(fabsf(crealf(ab[(long)j * ld])));
                /* off-diagonal: count twice */
                int imax = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j + 1; i <= imax; i++) {
                    float mag = cabsf(ab[(i - j) + ((long)j * ld)]);
                    if (mag != 0.0F) {
                        if (scale < mag) {
                            sumsq = 2.0F + (sumsq * (scale / mag) * (scale / mag));
                            scale = mag;
                        } else {
                            sumsq += 2.0F * (mag / scale) * (mag / scale);
                        }
                    }
                }
            }
        }
        #undef _UPDATE_SS
        value = scale * sqrtf(sumsq);
    }

    return value;
}
