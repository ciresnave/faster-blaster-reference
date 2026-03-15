#include <blas_reference.h>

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
LAPACK_AUX FBR_EXPORT double zlanhb_(char *norm, char *uplo, int *n, int *k,
                           double _Complex *ab, int *ldab, double *work) {
    int nn = *n, kk = *k, ld = *ldab;
    double value = 0.0;
    int upper = (*uplo == 'U' || *uplo == 'u');

    if (nn == 0) return 0.0;

    if (*norm == 'M' || *norm == 'm') {
        if (upper) {
            for (int j = 0; j < nn; j++) {
                int imin = (j - kk > 0) ? j - kk : 0;
                for (int i = imin; i <= j; i++) {
                    double mag = cabs(ab[(kk + i - j) + j * ld]);
                    if (mag > value) value = mag;
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                int imax = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j; i <= imax; i++) {
                    double mag = cabs(ab[(i - j) + j * ld]);
                    if (mag > value) value = mag;
                }
            }
        }
    } else if (*norm == 'O' || *norm == 'o' || *norm == '1' ||
               *norm == 'I' || *norm == 'i') {
        /* 1-norm = I-norm for Hermitian */
        for (int i = 0; i < nn; i++) work[i] = 0.0;

        if (upper) {
            for (int j = 0; j < nn; j++) {
                double diag = cabs(ab[kk + j * ld]);
                work[j] += diag;
                int imin = (j - kk > 0) ? j - kk : 0;
                for (int i = imin; i < j; i++) {
                    double mag = cabs(ab[(kk + i - j) + j * ld]);
                    work[i] += mag;
                    work[j] += mag;
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                double diag = cabs(ab[j * ld]);
                work[j] += diag;
                int imax = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j + 1; i <= imax; i++) {
                    double mag = cabs(ab[(i - j) + j * ld]);
                    work[i] += mag;
                    work[j] += mag;
                }
            }
        }

        for (int i = 0; i < nn; i++) {
            if (work[i] > value) value = work[i];
        }
    } else if (*norm == 'F' || *norm == 'f' || *norm == 'E' || *norm == 'e') {
        double scale = 0.0, sumsq = 1.0;
        if (upper) {
            for (int j = 0; j < nn; j++) {
                /* diagonal */
                double re = creal(ab[kk + j * ld]);
                double im = cimag(ab[kk + j * ld]);
                if (re != 0.0) {
                    double a_ = fabs(re);
                    if (scale < a_) { sumsq = 1.0 + sumsq*(scale/a_)*(scale/a_); scale = a_; }
                    else            { sumsq += (a_/scale)*(a_/scale); }
                }
                if (im != 0.0) {
                    double a_ = fabs(im);
                    if (scale < a_) { sumsq = 1.0 + sumsq*(scale/a_)*(scale/a_); scale = a_; }
                    else            { sumsq += (a_/scale)*(a_/scale); }
                }
                /* off-diagonal: count twice */
                int imin = (j - kk > 0) ? j - kk : 0;
                for (int i = imin; i < j; i++) {
                    re = creal(ab[(kk + i - j) + j * ld]);
                    im = cimag(ab[(kk + i - j) + j * ld]);
                    double mag = sqrt(re*re + im*im);
                    if (mag != 0.0) {
                        if (scale < mag) { sumsq = 2.0 + sumsq*(scale/mag)*(scale/mag) * 2.0; scale = mag; }
                        else             { sumsq += 2.0 * (mag/scale)*(mag/scale); }
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                double re = creal(ab[j * ld]);
                double im = cimag(ab[j * ld]);
                if (re != 0.0) {
                    double a_ = fabs(re);
                    if (scale < a_) { sumsq = 1.0 + sumsq*(scale/a_)*(scale/a_); scale = a_; }
                    else            { sumsq += (a_/scale)*(a_/scale); }
                }
                if (im != 0.0) {
                    double a_ = fabs(im);
                    if (scale < a_) { sumsq = 1.0 + sumsq*(scale/a_)*(scale/a_); scale = a_; }
                    else            { sumsq += (a_/scale)*(a_/scale); }
                }
                int imax = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j + 1; i <= imax; i++) {
                    re = creal(ab[(i - j) + j * ld]);
                    im = cimag(ab[(i - j) + j * ld]);
                    double mag = sqrt(re*re + im*im);
                    if (mag != 0.0) {
                        if (scale < mag) { sumsq = 2.0 + sumsq*(scale/mag)*(scale/mag) * 2.0; scale = mag; }
                        else             { sumsq += 2.0 * (mag/scale)*(mag/scale); }
                    }
                }
            }
        }
        value = scale * sqrt(sumsq);
    }

    return value;
}

/* zlanhb: no-underscore C alias */
double zlanhb(char *norm, char *uplo, int *n, int *k,
              double _Complex *ab, int *ldab, double *work) {
    return zlanhb_(norm, uplo, n, k, ab, ldab, work);
}
