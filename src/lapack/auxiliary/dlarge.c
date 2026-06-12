/* Pre- and post-multiply a matrix by a random orthogonal similarity transform. */
#include <blas_reference.h>
#include <math.h>
#include <stdint.h>

extern void xerbla_(char *srname, int *info);
extern void dlarnv_(int *idist, int *iseed, int *n, double *x);

static double dlarge_nrm2(int n, const double *x) {
    double sum = 0.0;

    for (int index = 0; index < n; ++index) {
        sum += x[index] * x[index];
    }

    return sqrt(sum);
}

LAPACK_AUX FBR_EXPORT void dlarge_(int *n, double *a, int *lda, int *iseed, double *work, int *info) {
    char srname[] = "DLARGE";
    double zero = 0.0;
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
        double tau = zero;
        double wn;
        double wa;
        int rows = n_value - row;
        double *vector = work;
        double *temp = work + n_value;

        dlarnv_(&idist, iseed, &rows, vector);

        wn = dlarge_nrm2(rows, vector);
        wa = copysign(wn, vector[0]);

        if (wn != zero) {
            double wb = vector[0] + wa;

            for (int index = 1; index < rows; ++index) {
                vector[index] /= wb;
            }

            vector[0] = 1.0;
            tau = wb / wa;
        }

        for (int column = 0; column < n_value; ++column) {
            double sum = 0.0;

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
            double sum = 0.0;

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
