/*
 * fb_tensor_aliases.c — Generic tensor aliases for appendix symbols.
 */

#include "../include/fb_tensor.h"

static size_t fb_tensor_total_elems(int ndim, const int *shape) {
    size_t total = 1;
    for (int index = 0; index < ndim; index++) {
        total *= (size_t)shape[index];
    }
    return total;
}

FBR_EXPORT fb_status_t fb_einsum(
    int ndim_A, const int *shape_A, const float *A,
    int ndim_B, const int *shape_B, const float *B,
    int ndim_C, const int *shape_C, float *C,
    const int *modes_A, const int *modes_B, const int *modes_C) {
    return fb_tensor_contract(ndim_A, shape_A, A,
                              ndim_B, shape_B, B,
                              ndim_C, shape_C, C,
                              1.0f, 0.0f,
                              modes_A, modes_B, modes_C);
}

FBR_EXPORT fb_status_t fb_tensor_contract_batched(
    int batch,
    int ndim_A, const int *shape_A, const float *A, size_t stride_A,
    int ndim_B, const int *shape_B, const float *B, size_t stride_B,
    int ndim_C, const int *shape_C, float *C, size_t stride_C,
    const int *modes_A, const int *modes_B, const int *modes_C,
    float alpha, float beta) {
    if (!A || !B || !C || batch <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    for (int batch_index = 0; batch_index < batch; batch_index++) {
        fb_status_t status = fb_tensor_contract(
            ndim_A, shape_A, A + (size_t)batch_index * stride_A,
            ndim_B, shape_B, B + (size_t)batch_index * stride_B,
            ndim_C, shape_C, C + (size_t)batch_index * stride_C,
            alpha, beta,
            modes_A, modes_B, modes_C);
        if (status != FB_STATUS_SUCCESS) {
            return status;
        }
    }

    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_transpose_scale(int ndim, const int *shape,
                                       const float *input, int dim1, int dim2,
                                       float scale, float *output) {
    fb_status_t status = fb_tensor_transpose(ndim, shape, input, dim1, dim2, output);
    if (status != FB_STATUS_SUCCESS) {
        return status;
    }

    size_t total = fb_tensor_total_elems(ndim, shape);
    for (size_t index = 0; index < total; index++) {
        output[index] *= scale;
    }

    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_einsum_d(
    int ndim_A, const int *shape_A, const double *A,
    int ndim_B, const int *shape_B, const double *B,
    int ndim_C, const int *shape_C, double *C,
    const int *modes_A, const int *modes_B, const int *modes_C) {
    return fb_tensor_contract_d(ndim_A, shape_A, A,
                                ndim_B, shape_B, B,
                                ndim_C, shape_C, C,
                                1.0, 0.0,
                                modes_A, modes_B, modes_C);
}

FBR_EXPORT fb_status_t fb_tensor_contract_batched_d(
    int batch,
    int ndim_A, const int *shape_A, const double *A, size_t stride_A,
    int ndim_B, const int *shape_B, const double *B, size_t stride_B,
    int ndim_C, const int *shape_C, double *C, size_t stride_C,
    const int *modes_A, const int *modes_B, const int *modes_C,
    double alpha, double beta) {
    if (!A || !B || !C || batch <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    for (int batch_index = 0; batch_index < batch; batch_index++) {
        fb_status_t status = fb_tensor_contract_d(
            ndim_A, shape_A, A + (size_t)batch_index * stride_A,
            ndim_B, shape_B, B + (size_t)batch_index * stride_B,
            ndim_C, shape_C, C + (size_t)batch_index * stride_C,
            alpha, beta,
            modes_A, modes_B, modes_C);
        if (status != FB_STATUS_SUCCESS) {
            return status;
        }
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_transpose_scale_d(int ndim, const int *shape,
                                         const double *input, int dim1, int dim2,
                                         double scale, double *output) {
    fb_status_t status = fb_tensor_transpose_d(ndim, shape, input, dim1, dim2, output);
    if (status != FB_STATUS_SUCCESS) {
        return status;
    }
    size_t total = fb_tensor_total_elems(ndim, shape);
    for (size_t index = 0; index < total; index++) {
        output[index] *= scale;
    }
    return FB_STATUS_SUCCESS;
}
