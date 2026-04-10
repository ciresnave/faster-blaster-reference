#include <blas_reference.h>

/*
 * ZLANHP - Complex double Hermitian packed matrix norm.
 * norm: 'M'=max-abs, '1'/'O'=1-norm, 'I'=inf-norm, 'F'/'E'=Frobenius
 * uplo: 'U' upper packed, 'L' lower packed
 * Upper: ap[i + j*(j+1)/2] = A(i,j) for i <= j
 * Lower: ap[i - j + j*(2n-j+1)/2] = A(i,j) for i >= j
 */
LAPACK_AUX FBR_EXPORT double zlanhp_(char *norm, char *uplo, int *n, double _Complex *ap, double *work) {
    int nn = *n;
    double value = 0.0;
    int upper = (*uplo == 'U' || *uplo == 'u');

    if (nn == 0) {
        return 0.0;
    }

    if (*norm == 'M' || *norm == 'm') {
        if (upper) {
            for (int j = 0; j < nn; j++) {
                for (int i = 0; i <= j; i++) {
                    int index = i + (j * (j + 1) / 2);
                    double mag = (i == j) ? fabs(creal(ap[index])) : cabs(ap[index]);
                    if (mag > value) {
                        value = mag;
                    }
                }
            }
        } else {
            int k = 0;
            for (int j = 0; j < nn; j++) {
                for (int i = j; i < nn; i++) {
                    double mag = (i == j) ? fabs(creal(ap[k])) : cabs(ap[k]);
                    k++;
                    if (mag > value) {
                        value = mag;
                    }
                }
            }
        }
    } else if (*norm == 'O' || *norm == 'o' || *norm == '1' ||
               *norm == 'I' || *norm == 'i') {
        /* 1-norm = I-norm for Hermitian */
        for (int i = 0; i < nn; i++) {
            work[i] = 0.0;
        }
        if (upper) {
            for (int j = 0; j < nn; j++) {
                work[j] += fabs(creal(ap[j + (j * (j + 1) / 2)]));
                for (int i = 0; i < j; i++) {
                    double mag = cabs(ap[i + (j * (j + 1) / 2)]);
                    work[i] += mag;
                    work[j] += mag;
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                int base = (j * (2 * nn - j + 1)) / 2;
                work[j] += fabs(creal(ap[base]));
                for (int i = j + 1; i < nn; i++) {
                    double mag = cabs(ap[base + (i - j)]);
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
        double scale = 0.0;
        double sumsq = 1.0;
        if (upper) {
            for (int j = 0; j < nn; j++) {
                /* diagonal */
                double re = creal(ap[j + (j * (j + 1) / 2)]);
                if (re != 0.0) {
                    double av = fabs(re);
                    if (scale < av) {
                        sumsq = 1.0 + (sumsq * (scale / av) * (scale / av));
                        scale = av;
                    } else {
                        sumsq += (av / scale) * (av / scale);
                    }
                }
                /* off-diagonal: count twice */
                for (int i = 0; i < j; i++) {
                    double mag = cabs(ap[i + (j * (j + 1) / 2)]);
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
                int base = (j * (2 * nn - j + 1)) / 2;
                double re = creal(ap[base]);
                if (re != 0.0) {
                    double av = fabs(re);
                    if (scale < av) {
                        sumsq = 1.0 + (sumsq * (scale / av) * (scale / av));
                        scale = av;
                    } else {
                        sumsq += (av / scale) * (av / scale);
                    }
                }
                for (int i = j + 1; i < nn; i++) {
                    double mag = cabs(ap[base + (i - j)]);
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
