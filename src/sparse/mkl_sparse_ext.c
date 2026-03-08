#include <blas_reference.h>

extern void *malloc(size_t size);

typedef int sparse_status_t;
typedef int sparse_operation_t;
typedef int sparse_index_base_t;

typedef struct {
    int type;
    int mode;
    int diag;
} matrix_descr;

typedef struct fb_mkl_sparse_matrix {
    sparse_index_base_t index_base;
    int rows;
    int cols;
    int *row_start;
    int *row_end;
    int *col_indx;
    float *values;
} fb_mkl_sparse_matrix_t;

typedef fb_mkl_sparse_matrix_t *sparse_matrix_t;

enum {
    SPARSE_STATUS_SUCCESS = 0,
    SPARSE_STATUS_NOT_INITIALIZED = 1,
    SPARSE_STATUS_ALLOC_FAILED = 2,
    SPARSE_STATUS_INVALID_VALUE = 3,
    SPARSE_STATUS_EXECUTION_FAILED = 4
};

enum {
    SPARSE_INDEX_BASE_ZERO = 0,
    SPARSE_INDEX_BASE_ONE = 1
};

enum {
    SPARSE_OPERATION_NON_TRANSPOSE = 10,
    SPARSE_OPERATION_TRANSPOSE = 11,
    SPARSE_OPERATION_CONJUGATE_TRANSPOSE = 12
};

FBR_EXPORT sparse_status_t mkl_sparse_s_create_csr(sparse_matrix_t *a, sparse_index_base_t indexing, int rows, int cols,
                                        int *rows_start, int *rows_end, int *col_indx, float *values) {
    if (!a || !rows_start || !rows_end || !col_indx || !values || rows <= 0 || cols <= 0) {
        return SPARSE_STATUS_INVALID_VALUE;
    }

    if (indexing != SPARSE_INDEX_BASE_ZERO && indexing != SPARSE_INDEX_BASE_ONE) {
        return SPARSE_STATUS_INVALID_VALUE;
    }

    fb_mkl_sparse_matrix_t *handle = (fb_mkl_sparse_matrix_t *) malloc(sizeof(fb_mkl_sparse_matrix_t));
    if (!handle) {
        return SPARSE_STATUS_ALLOC_FAILED;
    }

    handle->index_base = indexing;
    handle->rows = rows;
    handle->cols = cols;
    handle->row_start = rows_start;
    handle->row_end = rows_end;
    handle->col_indx = col_indx;
    handle->values = values;
    *a = handle;

    return SPARSE_STATUS_SUCCESS;
}

FBR_EXPORT sparse_status_t mkl_sparse_s_mv(sparse_operation_t operation, float alpha, sparse_matrix_t a, matrix_descr descr,
                                const float *x, float beta, float *y) {
    (void) descr;

    if (!a || !x || !y) {
        return SPARSE_STATUS_INVALID_VALUE;
    }

    int base = (a->index_base == SPARSE_INDEX_BASE_ONE) ? 1 : 0;

    if (operation == SPARSE_OPERATION_NON_TRANSPOSE) {
        for (int row = 0; row < a->rows; row++) {
            float sum = 0.0F;
            int start = a->row_start[row] - base;
            int end = a->row_end[row] - base;

            for (int index = start; index < end; index++) {
                int col = a->col_indx[index] - base;
                sum += a->values[index] * x[col];
            }

            y[row] = (alpha * sum) + (beta * y[row]);
        }
        return SPARSE_STATUS_SUCCESS;
    }

    if (operation == SPARSE_OPERATION_TRANSPOSE || operation == SPARSE_OPERATION_CONJUGATE_TRANSPOSE) {
        for (int col = 0; col < a->cols; col++) {
            y[col] *= beta;
        }

        for (int row = 0; row < a->rows; row++) {
            int start = a->row_start[row] - base;
            int end = a->row_end[row] - base;
            float row_x = x[row];

            for (int index = start; index < end; index++) {
                int col = a->col_indx[index] - base;
                y[col] += alpha * a->values[index] * row_x;
            }
        }
        return SPARSE_STATUS_SUCCESS;
    }

    return SPARSE_STATUS_INVALID_VALUE;
}
