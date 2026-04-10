/* ZLANSY - Compute norm of a complex symmetric matrix (double precision) */
#include "../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <ctype.h>

/**
 * ZLANSY - Returns the value of the one norm, Frobenius norm, infinity norm,
 * or the largest absolute value of any element of a complex symmetric matrix.
 *
 * Note: ZLANSY is for complex SYMMETRIC (not Hermitian) matrices.
 * For Hermitian matrices, use ZLANHE instead.
 */
LAPACK_AUX FBR_EXPORT double zlansy_(const char *norm, const char *uplo, const int *n, const double_complex *a,
                                     const int *lda, double *work) {
    double result = 0.0;
    char ntype = (char)toupper((unsigned char)norm[0]);
    char ul = (char)toupper((unsigned char)uplo[0]);

    if (*n == 0)
        return 0.0;

    if (ntype == 'M') {
        if (ul == 'U') {
            for (int j = 0; j < *n; j++)
                for (int i = 0; i <= j; i++) {
                    double mag = __builtin_cabs(a[i + j * *lda]);
                    if (mag > result)
                        result = mag;
                }
        } else {
            for (int j = 0; j < *n; j++)
                for (int i = j; i < *n; i++) {
                    double mag = __builtin_cabs(a[i + j * *lda]);
                    if (mag > result)
                        result = mag;
                }
        }
    } else if (ntype == 'I' || ntype == '1' || ntype == 'O') {
        for (int i = 0; i < *n; i++)
            work[i] = 0.0;

        if (ul == 'U') {
            for (int j = 0; j < *n; j++) {
                double sum = 0.0;
                for (int i = 0; i < j; i++) {
                    double mag = __builtin_cabs(a[i + j * *lda]);
                    sum += mag;
                    work[i] += mag;
                }
                work[j] = sum + __builtin_cabs(a[j + j * *lda]);
            }
        } else {
            for (int j = 0; j < *n; j++) {
                double sum = 0.0;
                for (int i = j + 1; i < *n; i++) {
                    double mag = __builtin_cabs(a[i + j * *lda]);
                    sum += mag;
                    work[i] += mag;
                }
                work[j] += sum + __builtin_cabs(a[j + j * *lda]);
            }
        }
        for (int i = 0; i < *n; i++)
            if (work[i] > result)
                result = work[i];
    } else if (ntype == 'F' || ntype == 'E') {
        double scale = 0.0;
        double sum = 1.0;

        if (ul == 'U') {
            for (int j = 1; j < *n; j++) {
                for (int i = 0; i < j; i++) {
                    double re = __real__(a[i + j * *lda]);
                    double im = __imag__(a[i + j * *lda]);
                    if (re != 0.0) {
                        double ar = fabs(re);
                        if (ar > scale) {
                            sum = 1.0 + sum * (scale / ar) * (scale / ar);
                            scale = ar;
                        } else {
                            sum += (ar / scale) * (ar / scale);
                        }
                    }
                    if (im != 0.0) {
                        double ai = fabs(im);
                        if (ai > scale) {
                            sum = 1.0 + sum * (scale / ai) * (scale / ai);
                            scale = ai;
                        } else {
                            sum += (ai / scale) * (ai / scale);
                        }
                    }
                }
            }
        } else {
            for (int j = 0; j < *n - 1; j++) {
                for (int i = j + 1; i < *n; i++) {
                    double re = __real__(a[i + j * *lda]);
                    double im = __imag__(a[i + j * *lda]);
                    if (re != 0.0) {
                        double ar = fabs(re);
                        if (ar > scale) {
                            sum = 1.0 + sum * (scale / ar) * (scale / ar);
                            scale = ar;
                        } else {
                            sum += (ar / scale) * (ar / scale);
                        }
                    }
                    if (im != 0.0) {
                        double ai = fabs(im);
                        if (ai > scale) {
                            sum = 1.0 + sum * (scale / ai) * (scale / ai);
                            scale = ai;
                        } else {
                            sum += (ai / scale) * (ai / scale);
                        }
                    }
                }
            }
        }
        sum *= 2.0;
        for (int i = 0; i < *n; i++) {
            double re = __real__(a[i + i * *lda]);
            double im = __imag__(a[i + i * *lda]);
            if (re != 0.0) {
                double ar = fabs(re);
                if (ar > scale) {
                    sum = 1.0 + sum * (scale / ar) * (scale / ar);
                    scale = ar;
                } else {
                    sum += (ar / scale) * (ar / scale);
                }
            }
            if (im != 0.0) {
                double ai = fabs(im);
                if (ai > scale) {
                    sum = 1.0 + sum * (scale / ai) * (scale / ai);
                    scale = ai;
                } else {
                    sum += (ai / scale) * (ai / scale);
                }
            }
        }
        result = scale * sqrt(sum);
    }

    return result;
}
