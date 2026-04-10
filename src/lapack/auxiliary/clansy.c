/* CLANSY - Compute norm of a complex symmetric matrix (single precision) */
#include "../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <ctype.h>

/**
 * CLANSY - Returns the value of the one norm, Frobenius norm, infinity norm,
 * or the largest absolute value of any element of a complex symmetric matrix.
 *
 * Note: CLANSY is for complex SYMMETRIC (not Hermitian) matrices.
 * For Hermitian matrices, use CLANHE instead.
 *
 * For complex symmetric A: A(i,j) = A(j,i) (no conjugation).
 */
LAPACK_AUX FBR_EXPORT float clansy_(const char *norm, const char *uplo, const int *n, const float_complex *a,
                                    const int *lda, float *work) {
    float result = 0.0f;
    char ntype = (char)toupper((unsigned char)norm[0]);
    char ul = (char)toupper((unsigned char)uplo[0]);

    if (*n == 0)
        return 0.0f;

    if (ntype == 'M') {
        /* Max norm: max |A(i,j)| over stored triangle */
        if (ul == 'U') {
            for (int j = 0; j < *n; j++)
                for (int i = 0; i <= j; i++) {
                    float mag = __builtin_cabsf(a[i + j * *lda]);
                    if (mag > result)
                        result = mag;
                }
        } else {
            for (int j = 0; j < *n; j++)
                for (int i = j; i < *n; i++) {
                    float mag = __builtin_cabsf(a[i + j * *lda]);
                    if (mag > result)
                        result = mag;
                }
        }
    } else if (ntype == 'I' || ntype == '1' || ntype == 'O') {
        /* 1-norm / infinity norm (equal for symmetric matrices) */
        for (int i = 0; i < *n; i++)
            work[i] = 0.0f;

        if (ul == 'U') {
            for (int j = 0; j < *n; j++) {
                float sum = 0.0f;
                for (int i = 0; i < j; i++) {
                    float mag = __builtin_cabsf(a[i + j * *lda]);
                    sum += mag;
                    work[i] += mag;
                }
                work[j] = sum + __builtin_cabsf(a[j + j * *lda]);
            }
        } else {
            for (int j = 0; j < *n; j++) {
                float sum = 0.0f;
                for (int i = j + 1; i < *n; i++) {
                    float mag = __builtin_cabsf(a[i + j * *lda]);
                    sum += mag;
                    work[i] += mag;
                }
                work[j] += sum + __builtin_cabsf(a[j + j * *lda]);
            }
        }
        for (int i = 0; i < *n; i++)
            if (work[i] > result)
                result = work[i];
    } else if (ntype == 'F' || ntype == 'E') {
        /* Frobenius norm */
        /* Process off-diagonal first (each counted twice for symmetry) */
        float scale = 0.0f;
        float sum = 1.0f;

        if (ul == 'U') {
            for (int j = 1; j < *n; j++) {
                for (int i = 0; i < j; i++) {
                    float re = __real__(a[i + j * *lda]);
                    float im = __imag__(a[i + j * *lda]);
                    if (re != 0.0f) {
                        float ar = fabsf(re);
                        if (ar > scale) {
                            sum = 1.0f + sum * (scale / ar) * (scale / ar);
                            scale = ar;
                        } else {
                            sum += (ar / scale) * (ar / scale);
                        }
                    }
                    if (im != 0.0f) {
                        float ai = fabsf(im);
                        if (ai > scale) {
                            sum = 1.0f + sum * (scale / ai) * (scale / ai);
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
                    float re = __real__(a[i + j * *lda]);
                    float im = __imag__(a[i + j * *lda]);
                    if (re != 0.0f) {
                        float ar = fabsf(re);
                        if (ar > scale) {
                            sum = 1.0f + sum * (scale / ar) * (scale / ar);
                            scale = ar;
                        } else {
                            sum += (ar / scale) * (ar / scale);
                        }
                    }
                    if (im != 0.0f) {
                        float ai = fabsf(im);
                        if (ai > scale) {
                            sum = 1.0f + sum * (scale / ai) * (scale / ai);
                            scale = ai;
                        } else {
                            sum += (ai / scale) * (ai / scale);
                        }
                    }
                }
            }
        }
        /* Double off-diagonal contribution */
        sum *= 2.0f;
        /* Add diagonal elements */
        for (int i = 0; i < *n; i++) {
            float re = __real__(a[i + i * *lda]);
            float im = __imag__(a[i + i * *lda]);
            if (re != 0.0f) {
                float ar = fabsf(re);
                if (ar > scale) {
                    sum = 1.0f + sum * (scale / ar) * (scale / ar);
                    scale = ar;
                } else {
                    sum += (ar / scale) * (ar / scale);
                }
            }
            if (im != 0.0f) {
                float ai = fabsf(im);
                if (ai > scale) {
                    sum = 1.0f + sum * (scale / ai) * (scale / ai);
                    scale = ai;
                } else {
                    sum += (ai / scale) * (ai / scale);
                }
            }
        }
        result = scale * sqrtf(sum);
    }

    return result;
}
