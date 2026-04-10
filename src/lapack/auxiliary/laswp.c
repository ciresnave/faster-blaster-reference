#include <blas_reference.h>

static void slaswp_swap_rows(int column_count, float *matrix, int lda, int left_row, int right_row) {
    for (int column = 0; column < column_count; ++column) {
        float temp = matrix[left_row + (column * lda)];
        matrix[left_row + (column * lda)] = matrix[right_row + (column * lda)];
        matrix[right_row + (column * lda)] = temp;
    }
}

static void dlaswp_swap_rows(int column_count, double *matrix, int lda, int left_row, int right_row) {
    for (int column = 0; column < column_count; ++column) {
        double temp = matrix[left_row + (column * lda)];
        matrix[left_row + (column * lda)] = matrix[right_row + (column * lda)];
        matrix[right_row + (column * lda)] = temp;
    }
}

LAPACK_AUX FBR_EXPORT void slaswp_(const int *n, float *A, const int *lda, const int *k1, const int *k2,
                                   const int *ipiv, const int *incx) {
    if (*n <= 0 || *k2 < *k1 || *incx == 0) {
        return;
    }

    if (*incx > 0) {
        int pivot_index = *k1 - 1;
        for (int row = *k1 - 1; row <= *k2 - 1; ++row) {
            int pivot_row = ipiv[pivot_index] - 1;
            if (pivot_row != row) {
                slaswp_swap_rows(*n, A, *lda, row, pivot_row);
            }
            pivot_index += *incx;
        }
    } else {
        int pivot_index = (*k1 - 1) + ((*k1 - *k2) * *incx);
        for (int row = *k2 - 1; row >= *k1 - 1; --row) {
            int pivot_row = ipiv[pivot_index] - 1;
            if (pivot_row != row) {
                slaswp_swap_rows(*n, A, *lda, row, pivot_row);
            }
            pivot_index += *incx;
        }
    }
}

LAPACK_AUX FBR_EXPORT void dlaswp_(const int *n, double *A, const int *lda, const int *k1, const int *k2,
                                   const int *ipiv, const int *incx) {
    if (*n <= 0 || *k2 < *k1 || *incx == 0) {
        return;
    }

    if (*incx > 0) {
        int pivot_index = *k1 - 1;
        for (int row = *k1 - 1; row <= *k2 - 1; ++row) {
            int pivot_row = ipiv[pivot_index] - 1;
            if (pivot_row != row) {
                dlaswp_swap_rows(*n, A, *lda, row, pivot_row);
            }
            pivot_index += *incx;
        }
    } else {
        int pivot_index = (*k1 - 1) + ((*k1 - *k2) * *incx);
        for (int row = *k2 - 1; row >= *k1 - 1; --row) {
            int pivot_row = ipiv[pivot_index] - 1;
            if (pivot_row != row) {
                dlaswp_swap_rows(*n, A, *lda, row, pivot_row);
            }
            pivot_index += *incx;
        }
    }
}
