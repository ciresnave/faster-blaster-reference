/* Pre- and post-multiply a matrix by a random orthogonal similarity transform. */
#include <blas_reference.h>
#include <math.h>
#include <stdint.h>

extern void xerbla_(char *srname, int *info);
extern void slarnv_(int *idist, int *iseed, int *n, float *x);

static float slarge_nrm2(int n, const float *x) {
    float sum = 0.0F;

    for (int index = 0; index < n; ++index) {
        sum += x[index] * x[index];
    }

    return sqrtf(sum);
}

LAPACK_AUX FBR_EXPORT void slarge_(int *n, float *a, int *lda, int *iseed, float *work, int *info) {
    char srname[] = "SLARGE";
    float zero = 0.0F;
    int idist = 3;
    int n_value;
    int lda_value;

    *info = 0;
    n_value = *n;
    lda_value = *lda;

    if (n_value < 0) {
        *info = -1;
    } else if (lda_value < ((n_value > 1) ? n_value : 1)) {
        *info = -3;
    }

    if (*info != 0) {
        int parameter = -*info;
        xerbla_(srname, &parameter);
        return;
    }

    for (int row = n_value - 1; row >= 0; --row) {
        float tau = zero;
        float wn;
        float wa;
        int rows = n_value - row;
        float *vector = work;
        float *temp = work + n_value;

        slarnv_(&idist, iseed, &rows, vector);

        wn = slarge_nrm2(rows, vector);
        wa = copysignf(wn, vector[0]);

        if (wn != zero) {
            float wb = vector[0] + wa;

            for (int index = 1; index < rows; ++index) {
                vector[index] /= wb;
            }

            vector[0] = 1.0F;
            tau = wb / wa;
        }

        for (int column = 0; column < n_value; ++column) {
            float sum = 0.0F;

            for (int offset = 0; offset < rows; ++offset) {
                sum += a[row + offset + (column * lda_value)] * vector[offset];
            }

            temp[column] = sum;
        }

        if (tau != zero) {
            for (int column = 0; column < n_value; ++column) {
                for (int offset = 0; offset < rows; ++offset) {
                    a[row + offset + (column * lda_value)] -= tau * vector[offset] * temp[column];
                }
            }
        }

        for (int current_row = 0; current_row < n_value; ++current_row) {
            float sum = 0.0F;

            for (int offset = 0; offset < rows; ++offset) {
                sum += a[current_row + ((row + offset) * lda_value)] * vector[offset];
            }

            temp[current_row] = sum;
        }

        if (tau != zero) {
            for (int offset = 0; offset < rows; ++offset) {
                for (int current_row = 0; current_row < n_value; ++current_row) {
                    a[current_row + ((row + offset) * lda_value)] -= tau * temp[current_row] * vector[offset];
                }
            }
        }
    }
}
