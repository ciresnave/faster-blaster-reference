/* slanhe - Norm of Hermitian matrix */
#include <blas_reference.h>
#include <ctype.h>

LAPACK_AUX FBR_EXPORT float slanhe_(char *norm, char *uplo, int *n, float *a, int *lda, float *work) {
    int nn = *n;
    int leading_dim = *lda;
    char norm_type = (char)toupper((unsigned char)norm[0]);
    char triangle = (char)toupper((unsigned char)uplo[0]);
    float result = 0.0F;
    float value;

    if (nn == 0) {
        return 0.0F;
    }

    if (norm_type == 'M') {
        if (triangle == 'U') {
            for (int column = 0; column < nn; column++) {
                for (int row = 0; row <= column; row++) {
                    value = fabsf(a[row + (column * leading_dim)]);
                    if (value > result) {
                        result = value;
                    }
                }
            }
        } else {
            for (int column = 0; column < nn; column++) {
                for (int row = column; row < nn; row++) {
                    value = fabsf(a[row + (column * leading_dim)]);
                    if (value > result) {
                        result = value;
                    }
                }
            }
        }
    } else if (norm_type == 'I' || norm_type == '1' || norm_type == 'O') {
        for (int index = 0; index < nn; index++) {
            work[index] = 0.0F;
        }

        if (triangle == 'U') {
            for (int column = 0; column < nn; column++) {
                float sum = 0.0F;

                for (int row = 0; row < column; row++) {
                    value = fabsf(a[row + (column * leading_dim)]);
                    sum += value;
                    work[row] += value;
                }

                work[column] = sum + fabsf(a[column + (column * leading_dim)]);
            }
        } else {
            for (int column = 0; column < nn; column++) {
                float sum = 0.0F;

                for (int row = column + 1; row < nn; row++) {
                    value = fabsf(a[row + (column * leading_dim)]);
                    sum += value;
                    work[row] += value;
                }

                work[column] += sum + fabsf(a[column + (column * leading_dim)]);
            }
        }

        for (int index = 0; index < nn; index++) {
            if (work[index] > result) {
                result = work[index];
            }
        }
    } else if (norm_type == 'F' || norm_type == 'E') {
        float scale = 0.0F;
        float sumsq = 1.0F;

        if (triangle == 'U') {
            for (int column = 1; column < nn; column++) {
                for (int row = 0; row < column; row++) {
                    value = fabsf(a[row + (column * leading_dim)]);
                    if (value != 0.0F) {
                        if (value > scale) {
                            sumsq = 1.0F + (sumsq * (scale / value) * (scale / value));
                            scale = value;
                        } else {
                            sumsq += (value / scale) * (value / scale);
                        }
                    }
                }
            }
        } else {
            for (int column = 0; column < nn - 1; column++) {
                for (int row = column + 1; row < nn; row++) {
                    value = fabsf(a[row + (column * leading_dim)]);
                    if (value != 0.0F) {
                        if (value > scale) {
                            sumsq = 1.0F + (sumsq * (scale / value) * (scale / value));
                            scale = value;
                        } else {
                            sumsq += (value / scale) * (value / scale);
                        }
                    }
                }
            }
        }

        sumsq *= 2.0F;
        for (int index = 0; index < nn; index++) {
            value = fabsf(a[index + (index * leading_dim)]);
            if (value != 0.0F) {
                if (value > scale) {
                    sumsq = 1.0F + (sumsq * (scale / value) * (scale / value));
                    scale = value;
                } else {
                    sumsq += (value / scale) * (value / scale);
                }
            }
        }

        result = scale * sqrtf(sumsq);
    }

    return result;
}
