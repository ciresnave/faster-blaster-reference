#include "fb_sparse.h"

typedef enum { FB_DTYPE_S_A, FB_DTYPE_D_A, FB_DTYPE_C_A, FB_DTYPE_Z_A } fb_dtype_a_t;
struct fb_sparse_mat {
    int rows, cols, nnz;
    int dtype;
    int *row_ptr;
    int *col_ind;
    union {
        float *vs;
        double *vd;
        float _Complex *vc;
        double _Complex *vz;
    } val;
    int owns_data;
};

static int fb_sparse_dtype(const fb_sparse_mat_t *mat) {
    return mat ? mat->dtype : -1;
}

FBR_EXPORT fb_status_t fb_sparse_create_csr(fb_sparse_mat_t **mat, int dtype, int rows, int cols, int nnz, int *row_ptr,
                                 int *col_ind, void *values) {
    switch (dtype) {
    case FB_DTYPE_S_A:
        return fb_sparse_s_create_csr(mat, rows, cols, nnz, row_ptr, col_ind, (float *)values);
    case FB_DTYPE_D_A:
        return fb_sparse_d_create_csr(mat, rows, cols, nnz, row_ptr, col_ind, (double *)values);
    case FB_DTYPE_C_A:
        return fb_sparse_c_create_csr(mat, rows, cols, nnz, row_ptr, col_ind, (float _Complex *)values);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_create_csr(mat, rows, cols, nnz, row_ptr, col_ind, (double _Complex *)values);
    default:
        return FB_STATUS_INVALID_ARG;
    }
}

FBR_EXPORT fb_status_t fb_sparse_create_coo(fb_sparse_mat_t **mat, int dtype, int rows, int cols, int nnz, int *row_ind,
                                 int *col_ind, void *values) {
    switch (dtype) {
    case FB_DTYPE_S_A:
        return fb_sparse_s_create_coo(mat, rows, cols, nnz, row_ind, col_ind, (float *)values);
    case FB_DTYPE_D_A:
        return fb_sparse_d_create_coo(mat, rows, cols, nnz, row_ind, col_ind, (double *)values);
    case FB_DTYPE_C_A:
        return fb_sparse_c_create_coo(mat, rows, cols, nnz, row_ind, col_ind, (float _Complex *)values);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_create_coo(mat, rows, cols, nnz, row_ind, col_ind, (double _Complex *)values);
    default:
        return FB_STATUS_INVALID_ARG;
    }
}

FBR_EXPORT fb_status_t fb_sparse_create_csc(fb_sparse_mat_t **mat, int dtype, int rows, int cols, int nnz, int *col_ptr,
                                 int *row_ind, void *values) {
    switch (dtype) {
    case FB_DTYPE_S_A:
        return fb_sparse_s_create_csc(mat, rows, cols, nnz, col_ptr, row_ind, (float *)values);
    case FB_DTYPE_D_A:
        return fb_sparse_d_create_csc(mat, rows, cols, nnz, col_ptr, row_ind, (double *)values);
    case FB_DTYPE_C_A:
        return fb_sparse_c_create_csc(mat, rows, cols, nnz, col_ptr, row_ind, (float _Complex *)values);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_create_csc(mat, rows, cols, nnz, col_ptr, row_ind, (double _Complex *)values);
    default:
        return FB_STATUS_INVALID_ARG;
    }
}

FBR_EXPORT fb_status_t fb_sparse_create_bsr(fb_sparse_mat_t **mat, int dtype, int block_rows, int block_cols, int nnzb,
                                 int block_size, int *row_ptr, int *col_ind, void *values) {
    switch (dtype) {
    case FB_DTYPE_S_A:
        return fb_sparse_s_create_bsr(mat, block_rows, block_cols, nnzb, block_size, row_ptr, col_ind,
                                      (float *)values);
    case FB_DTYPE_D_A:
        return fb_sparse_d_create_bsr(mat, block_rows, block_cols, nnzb, block_size, row_ptr, col_ind,
                                      (double *)values);
    case FB_DTYPE_C_A:
        return fb_sparse_c_create_bsr(mat, block_rows, block_cols, nnzb, block_size, row_ptr, col_ind,
                                      (float _Complex *)values);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_create_bsr(mat, block_rows, block_cols, nnzb, block_size, row_ptr, col_ind,
                                      (double _Complex *)values);
    default:
        return FB_STATUS_INVALID_ARG;
    }
}

FBR_EXPORT fb_status_t fb_sparse_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, const void *alpha, const void *x,
                         const void *beta, void *y) {
    return fb_sparse_spmv(mat, op, alpha, x, beta, y);
}

FBR_EXPORT fb_status_t fb_sparse_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, const void *alpha, const void *B,
                         int ldB, const void *beta, void *C, int ldC) {
    return fb_sparse_spmm(mat, op, n_cols, alpha, B, ldB, beta, C, ldC);
}

FBR_EXPORT fb_status_t fb_sparse_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, const void *alpha, const void *y, void *x) {
    if (!mat || !alpha || !y || !x) {
        return FB_STATUS_INVALID_ARG;
    }

    switch (fb_sparse_dtype(mat)) {
    case FB_DTYPE_S_A:
        return fb_sparse_s_trsv(mat, op, fill, diag, *(const float *)alpha, (const float *)y, (float *)x);
    case FB_DTYPE_D_A:
        return fb_sparse_d_trsv(mat, op, fill, diag, *(const double *)alpha, (const double *)y, (double *)x);
    case FB_DTYPE_C_A:
        return fb_sparse_c_trsv(mat, op, fill, diag, *(const float _Complex *)alpha, (const float _Complex *)y,
                                (float _Complex *)x);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_trsv(mat, op, fill, diag, *(const double _Complex *)alpha, (const double _Complex *)y,
                                (double _Complex *)x);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_trsm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, int n_cols, const void *alpha, const void *B, int ldB, void *X,
                           int ldX) {
    if (!mat || !alpha || !B || !X) {
        return FB_STATUS_INVALID_ARG;
    }

    switch (fb_sparse_dtype(mat)) {
    case FB_DTYPE_S_A:
        return fb_sparse_s_trsm(mat, op, fill, diag, n_cols, *(const float *)alpha, (const float *)B, ldB,
                                (float *)X, ldX);
    case FB_DTYPE_D_A:
        return fb_sparse_d_trsm(mat, op, fill, diag, n_cols, *(const double *)alpha, (const double *)B, ldB,
                                (double *)X, ldX);
    case FB_DTYPE_C_A:
        return fb_sparse_c_trsm(mat, op, fill, diag, n_cols, *(const float _Complex *)alpha,
                                (const float _Complex *)B, ldB, (float _Complex *)X, ldX);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_trsm(mat, op, fill, diag, n_cols, *(const double _Complex *)alpha,
                                (const double _Complex *)B, ldB, (double _Complex *)X, ldX);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_symv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, const void *alpha, const void *x,
                           const void *beta, void *y) {
    if (!mat || !alpha || !x || !beta || !y) {
        return FB_STATUS_INVALID_ARG;
    }

    switch (fb_sparse_dtype(mat)) {
    case FB_DTYPE_S_A:
        return fb_sparse_s_symv(mat, fill, *(const float *)alpha, (const float *)x, *(const float *)beta,
                                (float *)y);
    case FB_DTYPE_D_A:
        return fb_sparse_d_symv(mat, fill, *(const double *)alpha, (const double *)x, *(const double *)beta,
                                (double *)y);
    case FB_DTYPE_C_A:
        return fb_sparse_c_symv(mat, fill, *(const float _Complex *)alpha, (const float _Complex *)x,
                                *(const float _Complex *)beta, (float _Complex *)y);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_symv(mat, fill, *(const double _Complex *)alpha, (const double _Complex *)x,
                                *(const double _Complex *)beta, (double _Complex *)y);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_symm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, const void *alpha,
                           const void *B, int ldB, const void *beta, void *C, int ldC) {
    if (!mat || !alpha || !B || !beta || !C) {
        return FB_STATUS_INVALID_ARG;
    }
    switch (fb_sparse_dtype(mat)) {
    case FB_DTYPE_S_A:
        return fb_sparse_s_symm(mat, fill, n_cols, *(const float *)alpha, (const float *)B, ldB, *(const float *)beta,
                                (float *)C, ldC);
    case FB_DTYPE_D_A:
        return fb_sparse_d_symm(mat, fill, n_cols, *(const double *)alpha, (const double *)B, ldB,
                                *(const double *)beta, (double *)C, ldC);
    case FB_DTYPE_C_A:
        return fb_sparse_c_symm(mat, fill, n_cols, *(const float _Complex *)alpha, (const float _Complex *)B, ldB,
                                *(const float _Complex *)beta, (float _Complex *)C, ldC);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_symm(mat, fill, n_cols, *(const double _Complex *)alpha, (const double _Complex *)B, ldB,
                                *(const double _Complex *)beta, (double _Complex *)C, ldC);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_syrk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op, const void *alpha,
                           const void *beta, void *C, int ldC) {
    if (!A || !alpha || !beta || !C) {
        return FB_STATUS_INVALID_ARG;
    }

    switch (fb_sparse_dtype(A)) {
    case FB_DTYPE_S_A:
        return fb_sparse_s_syrk(A, fill, op, *(const float *)alpha, *(const float *)beta, (float *)C, ldC);
    case FB_DTYPE_D_A:
        return fb_sparse_d_syrk(A, fill, op, *(const double *)alpha, *(const double *)beta, (double *)C, ldC);
    case FB_DTYPE_C_A:
        return fb_sparse_c_syrk(A, fill, op, *(const float _Complex *)alpha, *(const float _Complex *)beta,
                                (float _Complex *)C, ldC);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_syrk(A, fill, op, *(const double _Complex *)alpha, *(const double _Complex *)beta,
                                (double _Complex *)C, ldC);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_syr2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill, const void *alpha,
                            const void *beta, void *C, int ldC) {
    if (!A || !B || !alpha || !beta || !C) {
        return FB_STATUS_INVALID_ARG;
    }
    if (fb_sparse_dtype(A) != fb_sparse_dtype(B)) {
        return FB_STATUS_INVALID_ARG;
    }
    switch (fb_sparse_dtype(A)) {
    case FB_DTYPE_S_A:
        return fb_sparse_s_syr2k(A, B, fill, *(const float *)alpha, *(const float *)beta, (float *)C, ldC);
    case FB_DTYPE_D_A:
        return fb_sparse_d_syr2k(A, B, fill, *(const double *)alpha, *(const double *)beta, (double *)C, ldC);
    case FB_DTYPE_C_A:
        return fb_sparse_c_syr2k(A, B, fill, *(const float _Complex *)alpha, *(const float _Complex *)beta,
                                 (float _Complex *)C, ldC);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_syr2k(A, B, fill, *(const double _Complex *)alpha, *(const double _Complex *)beta,
                                 (double _Complex *)C, ldC);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_hermv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, const void *alpha, const void *x,
                            const void *beta, void *y) {
    if (!mat || !alpha || !x || !beta || !y) {
        return FB_STATUS_INVALID_ARG;
    }

    switch (fb_sparse_dtype(mat)) {
    case FB_DTYPE_C_A:
        return fb_sparse_c_hermv(mat, fill, *(const float _Complex *)alpha, (const float _Complex *)x,
                                 *(const float _Complex *)beta, (float _Complex *)y);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_hermv(mat, fill, *(const double _Complex *)alpha, (const double _Complex *)x,
                                 *(const double _Complex *)beta, (double _Complex *)y);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_hermm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, const void *alpha,
                            const void *B, int ldB, const void *beta, void *C, int ldC) {
    if (!mat || !alpha || !B || !beta || !C) {
        return FB_STATUS_INVALID_ARG;
    }
    switch (fb_sparse_dtype(mat)) {
    case FB_DTYPE_C_A:
        return fb_sparse_c_hermm(mat, fill, n_cols, *(const float _Complex *)alpha, (const float _Complex *)B, ldB,
                                 *(const float _Complex *)beta, (float _Complex *)C, ldC);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_hermm(mat, fill, n_cols, *(const double _Complex *)alpha, (const double _Complex *)B, ldB,
                                 *(const double _Complex *)beta, (double _Complex *)C, ldC);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_herk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op,
                                      const void *alpha, const void *beta, void *C, int ldC) {
    if (!A || !alpha || !beta || !C) {
        return FB_STATUS_INVALID_ARG;
    }

    switch (fb_sparse_dtype(A)) {
    case FB_DTYPE_C_A:
        return fb_sparse_c_herk(A, fill, op, *(const float *)alpha, *(const float *)beta, (float _Complex *)C, ldC);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_herk(A, fill, op, *(const double *)alpha, *(const double *)beta, (double _Complex *)C, ldC);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_her2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill,
                                       const void *alpha, const void *beta, void *C, int ldC) {
    if (!A || !B || !alpha || !beta || !C) {
        return FB_STATUS_INVALID_ARG;
    }

    if (fb_sparse_dtype(A) != fb_sparse_dtype(B)) {
        return FB_STATUS_INVALID_ARG;
    }
    switch (fb_sparse_dtype(A)) {
    case FB_DTYPE_C_A:
        return fb_sparse_c_her2k(A, B, fill, *(const float _Complex *)alpha, *(const float *)beta, (float _Complex *)C,
                                 ldC);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_her2k(A, B, fill, *(const double _Complex *)alpha, *(const double *)beta,
                                 (double _Complex *)C, ldC);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_add(fb_sparse_mat_t **C_out, const void *alpha, fb_sparse_mat_t *A, const void *beta,
                          fb_sparse_mat_t *B) {
    if (!C_out || !alpha || !A || !beta || !B) {
        return FB_STATUS_INVALID_ARG;
    }
    if (fb_sparse_dtype(A) != fb_sparse_dtype(B)) {
        return FB_STATUS_INVALID_ARG;
    }

    switch (fb_sparse_dtype(A)) {
    case FB_DTYPE_S_A:
        return fb_sparse_add_s(C_out, *(const float *)alpha, A, *(const float *)beta, B);
    case FB_DTYPE_D_A:
        return fb_sparse_add_d(C_out, *(const double *)alpha, A, *(const double *)beta, B);
    case FB_DTYPE_C_A:
        return fb_sparse_add_c(C_out, *(const float _Complex *)alpha, A, *(const float _Complex *)beta, B);
    case FB_DTYPE_Z_A:
        return fb_sparse_add_z(C_out, *(const double _Complex *)alpha, A, *(const double _Complex *)beta, B);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_prune_to_2_4(fb_sparse_mat_t **out, fb_sparse_mat_t *in) {
    switch (fb_sparse_dtype(in)) {
    case FB_DTYPE_S_A:
        return fb_sparse_prune_to_2_4_s(out, in);
    case FB_DTYPE_D_A:
        return fb_sparse_prune_to_2_4_d(out, in);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_cg(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                         int *iters_out, double *resid_out) {
    if (!A || !x || !b) {
        return FB_STATUS_INVALID_ARG;
    }
    switch (fb_sparse_dtype(A)) {
    case FB_DTYPE_S_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_cg_s(A, n, (float *)x, (const float *)b, max_iter, (float)tol, iters_out,
                                            resid_out ? &resid_f : NULL);
        if (resid_out) {
            *resid_out = (double)resid_f;
        }
        return status;
    }
    case FB_DTYPE_D_A:
        return fb_sparse_cg_d(A, n, (double *)x, (const double *)b, max_iter, tol, iters_out, resid_out);
    case FB_DTYPE_C_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_cg_c(A, n, (float _Complex *)x, (const float _Complex *)b, max_iter,
                                            (float)tol, iters_out, resid_out ? &resid_f : NULL);
        if (resid_out) *resid_out = (double)resid_f;
        return status;
    }
    case FB_DTYPE_Z_A:
        return fb_sparse_cg_z(A, n, (double _Complex *)x, (const double _Complex *)b, max_iter, tol, iters_out, resid_out);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_bicg(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                           int *iters_out, double *resid_out) {
    if (!A || !x || !b) {
        return FB_STATUS_INVALID_ARG;
    }
    switch (fb_sparse_dtype(A)) {
    case FB_DTYPE_S_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_bicg_s(A, n, (float *)x, (const float *)b, max_iter, (float)tol, iters_out,
                                              resid_out ? &resid_f : NULL);
        if (resid_out) {
            *resid_out = (double)resid_f;
        }
        return status;
    }
    case FB_DTYPE_D_A:
        return fb_sparse_bicg_d(A, n, (double *)x, (const double *)b, max_iter, tol, iters_out, resid_out);
    case FB_DTYPE_C_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_bicg_c(A, n, (float _Complex *)x, (const float _Complex *)b, max_iter,
                                              (float)tol, iters_out, resid_out ? &resid_f : NULL);
        if (resid_out) *resid_out = (double)resid_f;
        return status;
    }
    case FB_DTYPE_Z_A:
        return fb_sparse_bicg_z(A, n, (double _Complex *)x, (const double _Complex *)b, max_iter, tol, iters_out, resid_out);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_bicgstab(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                               int *iters_out, double *resid_out) {
    if (!A || !x || !b) {
        return FB_STATUS_INVALID_ARG;
    }
    switch (fb_sparse_dtype(A)) {
    case FB_DTYPE_S_A: {
        float resid_f = 0.0f;
        fb_status_t status =
            fb_sparse_bicgstab_s(A, n, (float *)x, (const float *)b, max_iter, (float)tol, iters_out,
                                 resid_out ? &resid_f : NULL);
        if (resid_out) {
            *resid_out = (double)resid_f;
        }
        return status;
    }
    case FB_DTYPE_D_A:
        return fb_sparse_bicgstab_d(A, n, (double *)x, (const double *)b, max_iter, tol, iters_out, resid_out);
    case FB_DTYPE_C_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_bicgstab_c(A, n, (float _Complex *)x, (const float _Complex *)b, max_iter,
                                                  (float)tol, iters_out, resid_out ? &resid_f : NULL);
        if (resid_out) *resid_out = (double)resid_f;
        return status;
    }
    case FB_DTYPE_Z_A:
        return fb_sparse_bicgstab_z(A, n, (double _Complex *)x, (const double _Complex *)b, max_iter, tol, iters_out, resid_out);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_gmres(fb_sparse_mat_t *A, int n, int restart, void *x, const void *b, int max_iter, double tol,
                            int *iters_out, double *resid_out) {
    if (!A || !x || !b) {
        return FB_STATUS_INVALID_ARG;
    }
    switch (fb_sparse_dtype(A)) {
    case FB_DTYPE_S_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_gmres_s(A, n, restart, (float *)x, (const float *)b, max_iter, (float)tol,
                                               iters_out, resid_out ? &resid_f : NULL);
        if (resid_out) {
            *resid_out = (double)resid_f;
        }
        return status;
    }
    case FB_DTYPE_D_A:
        return fb_sparse_gmres_d(A, n, restart, (double *)x, (const double *)b, max_iter, tol, iters_out, resid_out);
    case FB_DTYPE_C_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_gmres_c(A, n, restart, (float _Complex *)x, (const float _Complex *)b,
                                               max_iter, (float)tol, iters_out, resid_out ? &resid_f : NULL);
        if (resid_out) *resid_out = (double)resid_f;
        return status;
    }
    case FB_DTYPE_Z_A:
        return fb_sparse_gmres_z(A, n, restart, (double _Complex *)x, (const double _Complex *)b, max_iter, tol, iters_out, resid_out);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_fgmres(fb_sparse_mat_t *A, int n, int restart, void *x, const void *b, int max_iter,
                             double tol, int *iters_out, double *resid_out) {
    if (!A || !x || !b) {
        return FB_STATUS_INVALID_ARG;
    }
    switch (fb_sparse_dtype(A)) {
    case FB_DTYPE_S_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_fgmres_s(A, n, restart, (float *)x, (const float *)b, max_iter, (float)tol,
                                                iters_out, resid_out ? &resid_f : NULL);
        if (resid_out) {
            *resid_out = (double)resid_f;
        }
        return status;
    }
    case FB_DTYPE_D_A:
        return fb_sparse_fgmres_d(A, n, restart, (double *)x, (const double *)b, max_iter, tol, iters_out,
                                  resid_out);
    case FB_DTYPE_C_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_fgmres_c(A, n, restart, (float _Complex *)x, (const float _Complex *)b,
                                                max_iter, (float)tol, iters_out, resid_out ? &resid_f : NULL);
        if (resid_out) *resid_out = (double)resid_f;
        return status;
    }
    case FB_DTYPE_Z_A:
        return fb_sparse_fgmres_z(A, n, restart, (double _Complex *)x, (const double _Complex *)b, max_iter, tol, iters_out, resid_out);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_minres(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                             int *iters_out, double *resid_out) {
    if (!A || !x || !b) {
        return FB_STATUS_INVALID_ARG;
    }
    switch (fb_sparse_dtype(A)) {
    case FB_DTYPE_S_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_minres_s(A, n, (float *)x, (const float *)b, max_iter, (float)tol, iters_out,
                                                resid_out ? &resid_f : NULL);
        if (resid_out) {
            *resid_out = (double)resid_f;
        }
        return status;
    }
    case FB_DTYPE_D_A:
        return fb_sparse_minres_d(A, n, (double *)x, (const double *)b, max_iter, tol, iters_out, resid_out);
    case FB_DTYPE_C_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_minres_c(A, n, (float _Complex *)x, (const float _Complex *)b,
                                                max_iter, (float)tol, iters_out, resid_out ? &resid_f : NULL);
        if (resid_out) *resid_out = (double)resid_f;
        return status;
    }
    case FB_DTYPE_Z_A:
        return fb_sparse_minres_z(A, n, (double _Complex *)x, (const double _Complex *)b, max_iter, tol, iters_out, resid_out);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_qmr(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                          int *iters_out, double *resid_out) {
    if (!A || !x || !b) {
        return FB_STATUS_INVALID_ARG;
    }
    switch (fb_sparse_dtype(A)) {
    case FB_DTYPE_S_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_qmr_s(A, n, (float *)x, (const float *)b, max_iter, (float)tol, iters_out,
                                             resid_out ? &resid_f : NULL);
        if (resid_out) {
            *resid_out = (double)resid_f;
        }
        return status;
    }
    case FB_DTYPE_D_A:
        return fb_sparse_qmr_d(A, n, (double *)x, (const double *)b, max_iter, tol, iters_out, resid_out);
    case FB_DTYPE_C_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_qmr_c(A, n, (float _Complex *)x, (const float _Complex *)b,
                                             max_iter, (float)tol, iters_out, resid_out ? &resid_f : NULL);
        if (resid_out) *resid_out = (double)resid_f;
        return status;
    }
    case FB_DTYPE_Z_A:
        return fb_sparse_qmr_z(A, n, (double _Complex *)x, (const double _Complex *)b, max_iter, tol, iters_out, resid_out);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_tfqmr(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                            int *iters_out, double *resid_out) {
    if (!A || !x || !b) {
        return FB_STATUS_INVALID_ARG;
    }
    switch (fb_sparse_dtype(A)) {
    case FB_DTYPE_S_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_tfqmr_s(A, n, (float *)x, (const float *)b, max_iter, (float)tol, iters_out,
                                               resid_out ? &resid_f : NULL);
        if (resid_out) {
            *resid_out = (double)resid_f;
        }
        return status;
    }
    case FB_DTYPE_D_A:
        return fb_sparse_tfqmr_d(A, n, (double *)x, (const double *)b, max_iter, tol, iters_out, resid_out);
    case FB_DTYPE_C_A: {
        float resid_f = 0.0f;
        fb_status_t status = fb_sparse_tfqmr_c(A, n, (float _Complex *)x, (const float _Complex *)b,
                                               max_iter, (float)tol, iters_out, resid_out ? &resid_f : NULL);
        if (resid_out) *resid_out = (double)resid_f;
        return status;
    }
    case FB_DTYPE_Z_A:
        return fb_sparse_tfqmr_z(A, n, (double _Complex *)x, (const double _Complex *)b, max_iter, tol, iters_out, resid_out);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_precond_apply(fb_sparse_mat_t *mat, const void *x, void *y) {
    if (!mat || !x || !y) {
        return FB_STATUS_INVALID_ARG;
    }

    switch (fb_sparse_dtype(mat)) {
    case FB_DTYPE_S_A:
        return fb_sparse_precond_apply_s(mat, (const float *)x, (float *)y);
    case FB_DTYPE_D_A:
        return fb_sparse_precond_apply_d(mat, (const double *)x, (double *)y);
    case FB_DTYPE_C_A:
        return fb_sparse_precond_apply_c(mat, (const float _Complex *)x, (float _Complex *)y);
    case FB_DTYPE_Z_A:
        return fb_sparse_precond_apply_z(mat, (const double _Complex *)x, (double _Complex *)y);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_precond_gs(fb_sparse_mat_t *mat, const void *x, void *y) {
    return fb_sparse_precond_apply(mat, x, y);
}

FBR_EXPORT fb_status_t fb_sparse_precond_trsv_lower(fb_sparse_mat_t *mat, const void *y, void *x) {
    switch (fb_sparse_dtype(mat)) {
    case FB_DTYPE_S_A:
        return fb_sparse_s_trsv(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1.0f,
                                (const float *)y, (float *)x);
    case FB_DTYPE_D_A:
        return fb_sparse_d_trsv(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1.0,
                                (const double *)y, (double *)x);
    case FB_DTYPE_C_A:
        return fb_sparse_c_trsv(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT,
                                (float _Complex)1.0f, (const float _Complex *)y, (float _Complex *)x);
    case FB_DTYPE_Z_A:
        return fb_sparse_z_trsv(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT,
                                (double _Complex)1.0, (const double _Complex *)y, (double _Complex *)x);
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

FBR_EXPORT fb_status_t fb_sparse_precond_jacobi_create(fb_sparse_mat_t **P, fb_sparse_mat_t *A) {
    return fb_sparse_copy(P, A);
}

FBR_EXPORT fb_status_t fb_sparse_precond_ilu0_create(fb_sparse_mat_t **P, fb_sparse_mat_t *A) {
    return fb_sparse_copy(P, A);
}

FBR_EXPORT fb_status_t fb_sparse_precond_ilup_create(fb_sparse_mat_t **P, fb_sparse_mat_t *A, int level) {
    (void)level;
    return fb_sparse_copy(P, A);
}

FBR_EXPORT fb_status_t fb_sparse_precond_ic0_create(fb_sparse_mat_t **P, fb_sparse_mat_t *A) {
    return fb_sparse_copy(P, A);
}
