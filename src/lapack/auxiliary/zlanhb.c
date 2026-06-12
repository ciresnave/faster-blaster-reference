#include <blas_reference.h>
#include <ctype.h>

/*
 * ZLANHB - Complex double Hermitian banded matrix norm.
 * norm: 'M'=max-abs, '1'/'O'=1-norm, 'I'=inf-norm, 'F'/'E'=Frobenius
 * uplo: 'U' upper band stored, 'L' lower band stored
 * n:    order of matrix
 * k:    number of super/sub-diagonals (bandwidth)
 * ab:   band storage (ldab x n). Upper: AB[k+i-j, j]=A(i,j), lower: AB[i-j, j]=A(i,j)
 * ldab: leading dimension of ab
 * work: workspace length n (used for 1/I norm)
 */
LAPACK_AUX FBR_EXPORT double zlanhb_(const char *norm, const char *uplo, const int *n, const int *k,
                                     const double _Complex *ab, const int *ldab, double *work) {
    int nn = *n, kk = *k, ld = *ldab;
    double value = 0.0;
    char norm_type = (char)toupper((unsigned char)norm[0]);
    int upper = (*uplo == 'U' || *uplo == 'u');

    if (nn == 0) return 0.0;

    if (norm_type == 'M') {
        if (upper) {
            for (int j = 0; j < nn; j++) {
                int imin = (j - kk > 0) ? j - kk : 0;
                for (int i = imin; i <= j; i++) {
                    int index = (kk + i - j) + (j * ld);
                    double mag = (i == j) ? fabs(creal(ab[index])) : cabs(ab[index]);
                    if (mag > value) value = mag;
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                int imax = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j; i <= imax; i++) {
                    int index = (i - j) + (j * ld);
                    double mag = (i == j) ? fabs(creal(ab[index])) : cabs(ab[index]);
                    if (mag > value) value = mag;
                }
            }
        }
    } else if (norm_type == 'O' || norm_type == '1' || norm_type == 'I') {
        /* 1-norm = I-norm for Hermitian */
        for (int i = 0; i < nn; i++) work[i] = 0.0;

        if (upper) {
            for (int j = 0; j < nn; j++) {
                double diag = fabs(creal(ab[kk + (j * ld)]));
                work[j] += diag;
                int imin = (j - kk > 0) ? j - kk : 0;
                for (int i = imin; i < j; i++) {
                    double mag = cabs(ab[(kk + i - j) + (j * ld)]);
                    work[i] += mag;
                    work[j] += mag;
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                double diag = fabs(creal(ab[j * ld]));
                work[j] += diag;
                int imax = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j + 1; i <= imax; i++) {
                    double mag = cabs(ab[(i - j) + (j * ld)]);
                    work[i] += mag;
                    work[j] += mag;
                }
            }
        }

        for (int i = 0; i < nn; i++) {
            if (work[i] > value) value = work[i];
        }
    } else if (norm_type == 'F' || norm_type == 'E') {
        double scale = 0.0, sumsq = 1.0;
        if (upper) {
            for (int j = 0; j < nn; j++) {
                /* diagonal */
                double diag = fabs(creal(ab[kk + (j * ld)]));
                if (diag != 0.0) {
                    if (scale < diag) {
                        sumsq = 1.0 + (sumsq * (scale / diag) * (scale / diag));
                        scale = diag;
                    } else {
                        sumsq += (diag / scale) * (diag / scale);
                    }
                }
                /* off-diagonal: count twice */
                int imin = (j - kk > 0) ? j - kk : 0;
                for (int i = imin; i < j; i++) {
                    double mag = cabs(ab[(kk + i - j) + (j * ld)]);
                    if (mag != 0.0) {
                        if (scale < mag) {
                            sumsq = 2.0 + (sumsq * (scale / mag) * (scale / mag));
                            scale = mag;
                        } else {
                            sumsq += 2.0 * (mag / scale) * (mag / scale);
                        }
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                double diag = fabs(creal(ab[j * ld]));
                if (diag != 0.0) {
                    if (scale < diag) {
                        sumsq = 1.0 + (sumsq * (scale / diag) * (scale / diag));
                        scale = diag;
                    } else {
                        sumsq += (diag / scale) * (diag / scale);
                    }
                }
                int imax = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j + 1; i <= imax; i++) {
                    double mag = cabs(ab[(i - j) + (j * ld)]);
                    if (mag != 0.0) {
                        if (scale < mag) {
                            sumsq = 2.0 + (sumsq * (scale / mag) * (scale / mag));
                            scale = mag;
                        } else {
                            sumsq += 2.0 * (mag / scale) * (mag / scale);
                        }
                    }
                }
            }
        }
        value = scale * sqrt(sumsq);
    }

    return value;
}
