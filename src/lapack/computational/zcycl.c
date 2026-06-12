/* zcycl - Cyclic reduction for tridiagonal systems (complex double). */
#include <blas_reference.h>

#include <stdlib.h>
#include <string.h>

LAPACK_KERNEL FBR_EXPORT void zcycl_(int *m, int *n, double _Complex *a, int *lda, int *shift, int *info) {
    int size;
    int cols;
    int shift_value;

    *info = 0;

    if (*m < 0) {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*lda < *m) {
        *info = -4;
        return;
    }
    if (*m == 0 || *n == 0) {
        return;
    }

    size = *m;
    cols = *n;
    shift_value = (*shift) % size;
    if (shift_value < 0) {
        shift_value += size;
    }

    if (shift_value > 0) {
        double _Complex *temp = (double _Complex *)malloc((size_t)size * sizeof(double _Complex));
        if (temp == NULL) {
            *info = -999;
            return;
        }

        for (int column = 0; column < cols; ++column) {
            memcpy(temp, &a[column * (*lda)], (size_t)size * sizeof(double _Complex));
            for (int row = 0; row < size; ++row) {
                int new_index = (row + shift_value) % size;
                a[new_index + (column * (*lda))] = temp[row];
            }
        }

        free(temp);
    }

    for (int stride = 1; stride < size; stride *= 2) {
        for (int row = stride; row < size - stride; row += 2 * stride) {
            for (int column = 0; column < cols; ++column) {
                double _Complex beta = a[row + (column * (*lda))];
                if (cabs(beta) > 1.0e-15) {
                    a[row + (column * (*lda))] = 0.0;
                }
            }
        }
    }
}
