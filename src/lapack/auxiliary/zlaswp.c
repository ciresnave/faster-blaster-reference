#include <blas_reference.h>

static void zlaswp_swap_rows(int column_count, double _Complex *matrix, int lda, int left_row, int right_row) {
    for (int column = 0; column < column_count; ++column) {
        double _Complex temp = matrix[left_row + (column * lda)];
        matrix[left_row + (column * lda)] = matrix[right_row + (column * lda)];
        matrix[right_row + (column * lda)] = temp;
    }
}

LAPACK_AUX FBR_EXPORT void zlaswp_(int *n, double _Complex *a, int *lda, int *k1, int *k2, int *ipiv, int *incx) {
    if (*n <= 0 || *k2 < *k1 || *incx == 0) {
        return;
    }

    if (*incx > 0) {
        int pivot_index = *k1 - 1;
        for (int row = *k1 - 1; row <= *k2 - 1; ++row) {
            int pivot_row = ipiv[pivot_index] - 1;
            if (pivot_row != row) {
                zlaswp_swap_rows(*n, a, *lda, row, pivot_row);
            }
            pivot_index += *incx;
        }
    } else {
        int pivot_index = (*k1 - 1) + ((*k1 - *k2) * *incx);
        for (int row = *k2 - 1; row >= *k1 - 1; --row) {
            int pivot_row = ipiv[pivot_index] - 1;
            if (pivot_row != row) {
                zlaswp_swap_rows(*n, a, *lda, row, pivot_row);
            }
            pivot_index += *incx;
        }
    }
}

