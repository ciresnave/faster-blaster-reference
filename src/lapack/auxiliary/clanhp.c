/* clanhp - Compute norm of Hermitian packed matrix (complex single precision) */
#include <blas_reference.h>

/*
 * norm: 'M'=max-abs, '1'/'O'=1-norm, 'I'=inf-norm, 'F'/'E'=Frobenius
 * uplo: 'U' upper triangle packed, 'L' lower triangle packed
 * n:    order of matrix
 * ap:   packed storage. Upper: ap[i + j*(j+1)/2] = A(i,j) for i <= j
 *       Lower: ap[i - j + j*(2n-j+1)/2] = A(i,j) for i >= j
 * work: workspace length n (used for 1/I norm)
 * Note: 1-norm = I-norm for Hermitian matrix.
 */
LAPACK_AUX FBR_EXPORT float clanhp_(char *norm, char *uplo, int *n, float _Complex *ap, float *work) {
    int nn = *n;
    float value = 0.0F;
    int upper = (*uplo == 'U' || *uplo == 'u');

    if (nn == 0) {
        return 0.0F;
    }

    if (*norm == 'M' || *norm == 'm') {
        int k = 0;
        if (upper) {
            for (int j = 0; j < nn; j++) {
                for (int i = 0; i <= j; i++) {
                    float mag = cabsf(ap[k++]);
                    if (mag > value) {
                        value = mag;
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                for (int i = j; i < nn; i++) {
                    float mag = cabsf(ap[k++]);
                    if (mag > value) {
                        value = mag;
                    }
                }
            }
        }
    } else if (*norm == 'O' || *norm == 'o' || *norm == '1' ||
               *norm == 'I' || *norm == 'i') {
        /* 1-norm = I-norm for Hermitian: compute row sums */
        for (int i = 0; i < nn; i++) {
            work[i] = 0.0F;
        }
        if (upper) {
            for (int j = 0; j < nn; j++) {
                /* diagonal: ap[j + j*(j+1)/2] = A(j,j) */
                work[j] += cabsf(ap[j + j*(j+1)/2]);
                /* off-diagonal: ap[i + j*(j+1)/2] = A(i,j) for i < j */
                for (int i = 0; i < j; i++) {
                    float mag = cabsf(ap[i + j*(j+1)/2]);
                    work[i] += mag;
                    work[j] += mag;
                }
            }
        } else {
            /* Lower packed: ap[j*(2n-j+1)/2 + (i-j)] = A(i,j) for i >= j */
            for (int j = 0; j < nn; j++) {
                int base = j * (2 * nn - j + 1) / 2;
                work[j] += cabsf(ap[base]);  /* diagonal */
                for (int i = j + 1; i < nn; i++) {
                    float mag = cabsf(ap[base + (i - j)]);
                    work[i] += mag;
                    work[j] += mag;
                }
            }
        }
        for (int i = 0; i < nn; i++) {
            if (work[i] > value) {
                value = work[i];
            }
        }
    } else if (*norm == 'F' || *norm == 'f' || *norm == 'E' || *norm == 'e') {
        float scale = 0.0F, sumsq = 1.0F;
        if (upper) {
            for (int j = 0; j < nn; j++) {
                /* diagonal */
                int idx = j + j * (j + 1) / 2;
                float re = crealf(ap[idx]);
                float im = cimagf(ap[idx]);
                if (re != 0.0F) {
                    float a_ = fabsf(re);
                    if (scale < a_) { sumsq = 1.0F + sumsq*(scale/a_)*(scale/a_); scale = a_; }
                    else            { sumsq += (a_/scale)*(a_/scale); }
                }
                if (im != 0.0F) {
                    float a_ = fabsf(im);
                    if (scale < a_) { sumsq = 1.0F + sumsq*(scale/a_)*(scale/a_); scale = a_; }
                    else            { sumsq += (a_/scale)*(a_/scale); }
                }
                /* off-diagonal: count twice for Hermitian */
                for (int i = 0; i < j; i++) {
                    re = crealf(ap[i + j * (j + 1) / 2]);
                    im = cimagf(ap[i + j * (j + 1) / 2]);
                    float mag = sqrtf(re*re + im*im);
                    if (mag != 0.0F) {
                        if (scale < mag) { sumsq = 2.0F + sumsq*(scale/mag)*(scale/mag) * 2.0F; scale = mag; }
                        else             { sumsq += 2.0F * (mag/scale)*(mag/scale); }
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                int base = j * (2 * nn - j + 1) / 2;
                float re = crealf(ap[base]);
                float im = cimagf(ap[base]);
                if (re != 0.0F) {
                    float a_ = fabsf(re);
                    if (scale < a_) { sumsq = 1.0F + sumsq*(scale/a_)*(scale/a_); scale = a_; }
                    else            { sumsq += (a_/scale)*(a_/scale); }
                }
                if (im != 0.0F) {
                    float a_ = fabsf(im);
                    if (scale < a_) { sumsq = 1.0F + sumsq*(scale/a_)*(scale/a_); scale = a_; }
                    else            { sumsq += (a_/scale)*(a_/scale); }
                }
                for (int i = j + 1; i < nn; i++) {
                    re = crealf(ap[base + (i - j)]);
                    im = cimagf(ap[base + (i - j)]);
                    float mag = sqrtf(re*re + im*im);
                    if (mag != 0.0F) {
                        if (scale < mag) { sumsq = 2.0F + sumsq*(scale/mag)*(scale/mag) * 2.0F; scale = mag; }
                        else             { sumsq += 2.0F * (mag/scale)*(mag/scale); }
                    }
                }
            }
        }
        value = scale * sqrtf(sumsq);
    }

    return value;
}

/* clanhp: no-underscore C alias */
LAPACK_AUX FBR_EXPORT float clanhp(char *norm, char *uplo, int *n, float _Complex *ap, float *work) {
    return clanhp_(norm, uplo, n, ap, work);
}

