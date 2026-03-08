#include <blas_reference.h>

extern void *malloc(size_t size);
extern void free(void *ptr);

static int fb_is_row_major(char ordering) {
    return (ordering == 'R' || ordering == 'r');
}

static int fb_is_transpose(char trans) {
    return (trans == 'T' || trans == 't' || trans == 'C' || trans == 'c');
}

static int fb_is_conj_transpose(char trans) {
    return (trans == 'C' || trans == 'c');
}

static long long fb_storage_size(int rows, int cols, int ld, int row_major) {
    if (rows <= 0 || cols <= 0 || ld <= 0) {
        return 0;
    }
    return row_major ? ((long long) rows * (long long) ld) : ((long long) cols * (long long) ld);
}

static size_t fb_idx(int row, int col, int ld, int row_major) {
    if (row_major) {
        return ((size_t) row * (size_t) ld) + (size_t) col;
    }
    return (size_t) row + ((size_t) col * (size_t) ld);
}

static void fb_somatcopy_core(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                              float *b, int ldb) {
    if (rows <= 0 || cols <= 0 || !a || !b || lda <= 0 || ldb <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int transposed = fb_is_transpose(trans);

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int src_i = transposed ? j : i;
            int src_j = transposed ? i : j;
            float value = a[fb_idx(src_i, src_j, lda, row_major)];
            b[fb_idx(i, j, ldb, row_major)] = alpha * value;
        }
    }
}

static void fb_domatcopy_core(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                              double *b, int ldb) {
    if (rows <= 0 || cols <= 0 || !a || !b || lda <= 0 || ldb <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int transposed = fb_is_transpose(trans);

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int src_i = transposed ? j : i;
            int src_j = transposed ? i : j;
            double value = a[fb_idx(src_i, src_j, lda, row_major)];
            b[fb_idx(i, j, ldb, row_major)] = alpha * value;
        }
    }
}

static void fb_comatcopy_core(char ordering, char trans, int rows, int cols, float _Complex alpha,
                              const float _Complex *a, int lda, float _Complex *b, int ldb) {
    if (rows <= 0 || cols <= 0 || !a || !b || lda <= 0 || ldb <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int transposed = fb_is_transpose(trans);
    int conjugate = fb_is_conj_transpose(trans);

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int src_i = transposed ? j : i;
            int src_j = transposed ? i : j;
            float _Complex value = a[fb_idx(src_i, src_j, lda, row_major)];
            if (conjugate) {
                value = conjf(value);
            }
            b[fb_idx(i, j, ldb, row_major)] = alpha * value;
        }
    }
}

static void fb_zomatcopy_core(char ordering, char trans, int rows, int cols, double _Complex alpha,
                              const double _Complex *a, int lda, double _Complex *b, int ldb) {
    if (rows <= 0 || cols <= 0 || !a || !b || lda <= 0 || ldb <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int transposed = fb_is_transpose(trans);
    int conjugate = fb_is_conj_transpose(trans);

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int src_i = transposed ? j : i;
            int src_j = transposed ? i : j;
            double _Complex value = a[fb_idx(src_i, src_j, lda, row_major)];
            if (conjugate) {
                value = conj(value);
            }
            b[fb_idx(i, j, ldb, row_major)] = alpha * value;
        }
    }
}

static void fb_somatcopy2_core(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                               int stridea, float *b, int ldb, int strideb) {
    if (rows <= 0 || cols <= 0 || !a || !b || lda <= 0 || ldb <= 0 || stridea <= 0 || strideb <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int transposed = fb_is_transpose(trans);

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int src_i = transposed ? j : i;
            int src_j = transposed ? i : j;
            size_t src_index = fb_idx(src_i, src_j, lda, row_major);
            size_t dst_index = fb_idx(i, j, ldb, row_major);
            float value = a[src_index * (size_t) stridea];
            b[dst_index * (size_t) strideb] = alpha * value;
        }
    }
}

static void fb_domatcopy2_core(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                               int stridea, double *b, int ldb, int strideb) {
    if (rows <= 0 || cols <= 0 || !a || !b || lda <= 0 || ldb <= 0 || stridea <= 0 || strideb <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int transposed = fb_is_transpose(trans);

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int src_i = transposed ? j : i;
            int src_j = transposed ? i : j;
            size_t src_index = fb_idx(src_i, src_j, lda, row_major);
            size_t dst_index = fb_idx(i, j, ldb, row_major);
            double value = a[src_index * (size_t) stridea];
            b[dst_index * (size_t) strideb] = alpha * value;
        }
    }
}

static void fb_comatcopy2_core(char ordering, char trans, int rows, int cols, float _Complex alpha,
                               const float _Complex *a, int lda, int stridea, float _Complex *b, int ldb,
                               int strideb) {
    if (rows <= 0 || cols <= 0 || !a || !b || lda <= 0 || ldb <= 0 || stridea <= 0 || strideb <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int transposed = fb_is_transpose(trans);
    int conjugate = fb_is_conj_transpose(trans);

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int src_i = transposed ? j : i;
            int src_j = transposed ? i : j;
            size_t src_index = fb_idx(src_i, src_j, lda, row_major);
            size_t dst_index = fb_idx(i, j, ldb, row_major);
            float _Complex value = a[src_index * (size_t) stridea];
            if (conjugate) {
                value = conjf(value);
            }
            b[dst_index * (size_t) strideb] = alpha * value;
        }
    }
}

static void fb_zomatcopy2_core(char ordering, char trans, int rows, int cols, double _Complex alpha,
                               const double _Complex *a, int lda, int stridea, double _Complex *b, int ldb,
                               int strideb) {
    if (rows <= 0 || cols <= 0 || !a || !b || lda <= 0 || ldb <= 0 || stridea <= 0 || strideb <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int transposed = fb_is_transpose(trans);
    int conjugate = fb_is_conj_transpose(trans);

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int src_i = transposed ? j : i;
            int src_j = transposed ? i : j;
            size_t src_index = fb_idx(src_i, src_j, lda, row_major);
            size_t dst_index = fb_idx(i, j, ldb, row_major);
            double _Complex value = a[src_index * (size_t) stridea];
            if (conjugate) {
                value = conj(value);
            }
            b[dst_index * (size_t) strideb] = alpha * value;
        }
    }
}

static void fb_simatcopy_core(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda,
                              int ldb) {
    if (rows <= 0 || cols <= 0 || !ab || lda <= 0 || ldb <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    long long out_size = fb_storage_size(rows, cols, ldb, row_major);
    if (out_size <= 0) {
        return;
    }

    float *tmp = (float *) malloc((size_t) out_size * sizeof(float));
    if (!tmp) {
        return;
    }

    fb_somatcopy_core(ordering, trans, rows, cols, alpha, ab, lda, tmp, ldb);
    for (long long index = 0; index < out_size; index++) {
        ab[index] = tmp[index];
    }
    free(tmp);
}

static void fb_dimatcopy_core(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda,
                              int ldb) {
    if (rows <= 0 || cols <= 0 || !ab || lda <= 0 || ldb <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    long long out_size = fb_storage_size(rows, cols, ldb, row_major);
    if (out_size <= 0) {
        return;
    }

    double *tmp = (double *) malloc((size_t) out_size * sizeof(double));
    if (!tmp) {
        return;
    }

    fb_domatcopy_core(ordering, trans, rows, cols, alpha, ab, lda, tmp, ldb);
    for (long long index = 0; index < out_size; index++) {
        ab[index] = tmp[index];
    }
    free(tmp);
}

static void fb_cimatcopy_core(char ordering, char trans, int rows, int cols, float _Complex alpha, float _Complex *ab,
                              int lda, int ldb) {
    if (rows <= 0 || cols <= 0 || !ab || lda <= 0 || ldb <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    long long out_size = fb_storage_size(rows, cols, ldb, row_major);
    if (out_size <= 0) {
        return;
    }

    float _Complex *tmp = (float _Complex *) malloc((size_t) out_size * sizeof(float _Complex));
    if (!tmp) {
        return;
    }

    fb_comatcopy_core(ordering, trans, rows, cols, alpha, ab, lda, tmp, ldb);
    for (long long index = 0; index < out_size; index++) {
        ab[index] = tmp[index];
    }
    free(tmp);
}

static void fb_zimatcopy_core(char ordering, char trans, int rows, int cols, double _Complex alpha,
                              double _Complex *ab, int lda, int ldb) {
    if (rows <= 0 || cols <= 0 || !ab || lda <= 0 || ldb <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    long long out_size = fb_storage_size(rows, cols, ldb, row_major);
    if (out_size <= 0) {
        return;
    }

    double _Complex *tmp = (double _Complex *) malloc((size_t) out_size * sizeof(double _Complex));
    if (!tmp) {
        return;
    }

    fb_zomatcopy_core(ordering, trans, rows, cols, alpha, ab, lda, tmp, ldb);
    for (long long index = 0; index < out_size; index++) {
        ab[index] = tmp[index];
    }
    free(tmp);
}

static void fb_somatadd_core(char ordering, char transa, char transb, int rows, int cols, float alpha,
                             const float *a, int lda, float beta, const float *b, int ldb, float *c, int ldc) {
    if (rows <= 0 || cols <= 0 || !a || !b || !c || lda <= 0 || ldb <= 0 || ldc <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int trans_a = fb_is_transpose(transa);
    int trans_b = fb_is_transpose(transb);

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int a_i = trans_a ? j : i;
            int a_j = trans_a ? i : j;
            int b_i = trans_b ? j : i;
            int b_j = trans_b ? i : j;
            float av = a[fb_idx(a_i, a_j, lda, row_major)];
            float bv = b[fb_idx(b_i, b_j, ldb, row_major)];
            c[fb_idx(i, j, ldc, row_major)] = (alpha * av) + (beta * bv);
        }
    }
}

static void fb_domatadd_core(char ordering, char transa, char transb, int rows, int cols, double alpha,
                             const double *a, int lda, double beta, const double *b, int ldb, double *c, int ldc) {
    if (rows <= 0 || cols <= 0 || !a || !b || !c || lda <= 0 || ldb <= 0 || ldc <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int trans_a = fb_is_transpose(transa);
    int trans_b = fb_is_transpose(transb);

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int a_i = trans_a ? j : i;
            int a_j = trans_a ? i : j;
            int b_i = trans_b ? j : i;
            int b_j = trans_b ? i : j;
            double av = a[fb_idx(a_i, a_j, lda, row_major)];
            double bv = b[fb_idx(b_i, b_j, ldb, row_major)];
            c[fb_idx(i, j, ldc, row_major)] = (alpha * av) + (beta * bv);
        }
    }
}

static void fb_comatadd_core(char ordering, char transa, char transb, int rows, int cols, float _Complex alpha,
                             const float _Complex *a, int lda, float _Complex beta, const float _Complex *b, int ldb,
                             float _Complex *c, int ldc) {
    if (rows <= 0 || cols <= 0 || !a || !b || !c || lda <= 0 || ldb <= 0 || ldc <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int trans_a = fb_is_transpose(transa);
    int trans_b = fb_is_transpose(transb);
    int conj_a = fb_is_conj_transpose(transa);
    int conj_b = fb_is_conj_transpose(transb);

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int a_i = trans_a ? j : i;
            int a_j = trans_a ? i : j;
            int b_i = trans_b ? j : i;
            int b_j = trans_b ? i : j;
            float _Complex av = a[fb_idx(a_i, a_j, lda, row_major)];
            float _Complex bv = b[fb_idx(b_i, b_j, ldb, row_major)];
            if (conj_a) {
                av = conjf(av);
            }
            if (conj_b) {
                bv = conjf(bv);
            }
            c[fb_idx(i, j, ldc, row_major)] = (alpha * av) + (beta * bv);
        }
    }
}

static void fb_zomatadd_core(char ordering, char transa, char transb, int rows, int cols, double _Complex alpha,
                             const double _Complex *a, int lda, double _Complex beta, const double _Complex *b,
                             int ldb, double _Complex *c, int ldc) {
    if (rows <= 0 || cols <= 0 || !a || !b || !c || lda <= 0 || ldb <= 0 || ldc <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int trans_a = fb_is_transpose(transa);
    int trans_b = fb_is_transpose(transb);
    int conj_a = fb_is_conj_transpose(transa);
    int conj_b = fb_is_conj_transpose(transb);

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int a_i = trans_a ? j : i;
            int a_j = trans_a ? i : j;
            int b_i = trans_b ? j : i;
            int b_j = trans_b ? i : j;
            double _Complex av = a[fb_idx(a_i, a_j, lda, row_major)];
            double _Complex bv = b[fb_idx(b_i, b_j, ldb, row_major)];
            if (conj_a) {
                av = conj(av);
            }
            if (conj_b) {
                bv = conj(bv);
            }
            c[fb_idx(i, j, ldc, row_major)] = (alpha * av) + (beta * bv);
        }
    }
}

FBR_EXPORT void mkl_simatcopy(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda, int ldb) {
    fb_simatcopy_core(ordering, trans, rows, cols, alpha, ab, lda, ldb);
}

FBR_EXPORT void mkl_dimatcopy(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda, int ldb) {
    fb_dimatcopy_core(ordering, trans, rows, cols, alpha, ab, lda, ldb);
}

FBR_EXPORT void mkl_cimatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha, float _Complex *ab, int lda,
                   int ldb) {
    fb_cimatcopy_core(ordering, trans, rows, cols, alpha, ab, lda, ldb);
}

FBR_EXPORT void mkl_zimatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha, double _Complex *ab, int lda,
                   int ldb) {
    fb_zimatcopy_core(ordering, trans, rows, cols, alpha, ab, lda, ldb);
}

FBR_EXPORT void mkl_simatcopy_batch(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda, int ldb,
                         int batch_size) {
    if (!ab || batch_size <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int src_rows = fb_is_transpose(trans) ? cols : rows;
    int src_cols = fb_is_transpose(trans) ? rows : cols;
    long long src_size = fb_storage_size(src_rows, src_cols, lda, row_major);
    long long dst_size = fb_storage_size(rows, cols, ldb, row_major);
    long long step = (src_size > dst_size) ? src_size : dst_size;

    if (step <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_simatcopy_core(ordering, trans, rows, cols, alpha, ab + ((long long) batch * step), lda, ldb);
    }
}

FBR_EXPORT void mkl_dimatcopy_batch(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda, int ldb,
                         int batch_size) {
    if (!ab || batch_size <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int src_rows = fb_is_transpose(trans) ? cols : rows;
    int src_cols = fb_is_transpose(trans) ? rows : cols;
    long long src_size = fb_storage_size(src_rows, src_cols, lda, row_major);
    long long dst_size = fb_storage_size(rows, cols, ldb, row_major);
    long long step = (src_size > dst_size) ? src_size : dst_size;

    if (step <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_dimatcopy_core(ordering, trans, rows, cols, alpha, ab + ((long long) batch * step), lda, ldb);
    }
}

FBR_EXPORT void mkl_cimatcopy_batch(char ordering, char trans, int rows, int cols, float _Complex alpha, float _Complex *ab,
                         int lda, int ldb, int batch_size) {
    if (!ab || batch_size <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int src_rows = fb_is_transpose(trans) ? cols : rows;
    int src_cols = fb_is_transpose(trans) ? rows : cols;
    long long src_size = fb_storage_size(src_rows, src_cols, lda, row_major);
    long long dst_size = fb_storage_size(rows, cols, ldb, row_major);
    long long step = (src_size > dst_size) ? src_size : dst_size;

    if (step <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_cimatcopy_core(ordering, trans, rows, cols, alpha, ab + ((long long) batch * step), lda, ldb);
    }
}

FBR_EXPORT void mkl_zimatcopy_batch(char ordering, char trans, int rows, int cols, double _Complex alpha, double _Complex *ab,
                         int lda, int ldb, int batch_size) {
    if (!ab || batch_size <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int src_rows = fb_is_transpose(trans) ? cols : rows;
    int src_cols = fb_is_transpose(trans) ? rows : cols;
    long long src_size = fb_storage_size(src_rows, src_cols, lda, row_major);
    long long dst_size = fb_storage_size(rows, cols, ldb, row_major);
    long long step = (src_size > dst_size) ? src_size : dst_size;

    if (step <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_zimatcopy_core(ordering, trans, rows, cols, alpha, ab + ((long long) batch * step), lda, ldb);
    }
}

FBR_EXPORT void mkl_simatcopy_batch_strided(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda,
                                 int ldb, long long stride_ab, int batch_size) {
    if (!ab || batch_size <= 0 || stride_ab <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_simatcopy_core(ordering, trans, rows, cols, alpha, ab + ((long long) batch * stride_ab), lda, ldb);
    }
}

FBR_EXPORT void mkl_dimatcopy_batch_strided(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda,
                                 int ldb, long long stride_ab, int batch_size) {
    if (!ab || batch_size <= 0 || stride_ab <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_dimatcopy_core(ordering, trans, rows, cols, alpha, ab + ((long long) batch * stride_ab), lda, ldb);
    }
}

FBR_EXPORT void mkl_cimatcopy_batch_strided(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                 float _Complex *ab, int lda, int ldb, long long stride_ab, int batch_size) {
    if (!ab || batch_size <= 0 || stride_ab <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_cimatcopy_core(ordering, trans, rows, cols, alpha, ab + ((long long) batch * stride_ab), lda, ldb);
    }
}

FBR_EXPORT void mkl_zimatcopy_batch_strided(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                 double _Complex *ab, int lda, int ldb, long long stride_ab, int batch_size) {
    if (!ab || batch_size <= 0 || stride_ab <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_zimatcopy_core(ordering, trans, rows, cols, alpha, ab + ((long long) batch * stride_ab), lda, ldb);
    }
}

FBR_EXPORT void mkl_somatcopy(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda, float *b,
                   int ldb) {
    fb_somatcopy_core(ordering, trans, rows, cols, alpha, a, lda, b, ldb);
}

FBR_EXPORT void mkl_domatcopy(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda, double *b,
                   int ldb) {
    fb_domatcopy_core(ordering, trans, rows, cols, alpha, a, lda, b, ldb);
}

FBR_EXPORT void mkl_comatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha, const float _Complex *a,
                   int lda, float _Complex *b, int ldb) {
    fb_comatcopy_core(ordering, trans, rows, cols, alpha, a, lda, b, ldb);
}

FBR_EXPORT void mkl_zomatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha, const double _Complex *a,
                   int lda, double _Complex *b, int ldb) {
    fb_zomatcopy_core(ordering, trans, rows, cols, alpha, a, lda, b, ldb);
}

FBR_EXPORT void mkl_somatcopy2(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                    int stridea, float *b, int ldb, int strideb) {
    fb_somatcopy2_core(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb);
}

FBR_EXPORT void mkl_domatcopy2(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                    int stridea, double *b, int ldb, int strideb) {
    fb_domatcopy2_core(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb);
}

FBR_EXPORT void mkl_comatcopy2(char ordering, char trans, int rows, int cols, float _Complex alpha, const float _Complex *a,
                    int lda, int stridea, float _Complex *b, int ldb, int strideb) {
    fb_comatcopy2_core(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb);
}

FBR_EXPORT void mkl_zomatcopy2(char ordering, char trans, int rows, int cols, double _Complex alpha, const double _Complex *a,
                    int lda, int stridea, double _Complex *b, int ldb, int strideb) {
    fb_zomatcopy2_core(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb);
}

FBR_EXPORT void mkl_somatcopy_batch(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                         float *b, int ldb, int batch_size) {
    if (!a || !b || batch_size <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int src_rows = fb_is_transpose(trans) ? cols : rows;
    int src_cols = fb_is_transpose(trans) ? rows : cols;
    long long step_a = fb_storage_size(src_rows, src_cols, lda, row_major);
    long long step_b = fb_storage_size(rows, cols, ldb, row_major);

    if (step_a <= 0 || step_b <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_somatcopy_core(ordering, trans, rows, cols, alpha, a + ((long long) batch * step_a), lda,
                          b + ((long long) batch * step_b), ldb);
    }
}

FBR_EXPORT void mkl_domatcopy_batch(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                         double *b, int ldb, int batch_size) {
    if (!a || !b || batch_size <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int src_rows = fb_is_transpose(trans) ? cols : rows;
    int src_cols = fb_is_transpose(trans) ? rows : cols;
    long long step_a = fb_storage_size(src_rows, src_cols, lda, row_major);
    long long step_b = fb_storage_size(rows, cols, ldb, row_major);

    if (step_a <= 0 || step_b <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_domatcopy_core(ordering, trans, rows, cols, alpha, a + ((long long) batch * step_a), lda,
                          b + ((long long) batch * step_b), ldb);
    }
}

FBR_EXPORT void mkl_comatcopy_batch(char ordering, char trans, int rows, int cols, float _Complex alpha,
                         const float _Complex *a, int lda, float _Complex *b, int ldb, int batch_size) {
    if (!a || !b || batch_size <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int src_rows = fb_is_transpose(trans) ? cols : rows;
    int src_cols = fb_is_transpose(trans) ? rows : cols;
    long long step_a = fb_storage_size(src_rows, src_cols, lda, row_major);
    long long step_b = fb_storage_size(rows, cols, ldb, row_major);

    if (step_a <= 0 || step_b <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_comatcopy_core(ordering, trans, rows, cols, alpha, a + ((long long) batch * step_a), lda,
                          b + ((long long) batch * step_b), ldb);
    }
}

FBR_EXPORT void mkl_zomatcopy_batch(char ordering, char trans, int rows, int cols, double _Complex alpha,
                         const double _Complex *a, int lda, double _Complex *b, int ldb, int batch_size) {
    if (!a || !b || batch_size <= 0) {
        return;
    }

    int row_major = fb_is_row_major(ordering);
    int src_rows = fb_is_transpose(trans) ? cols : rows;
    int src_cols = fb_is_transpose(trans) ? rows : cols;
    long long step_a = fb_storage_size(src_rows, src_cols, lda, row_major);
    long long step_b = fb_storage_size(rows, cols, ldb, row_major);

    if (step_a <= 0 || step_b <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_zomatcopy_core(ordering, trans, rows, cols, alpha, a + ((long long) batch * step_a), lda,
                          b + ((long long) batch * step_b), ldb);
    }
}

FBR_EXPORT void mkl_somatcopy_batch_strided(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                                 long long stridea, float *b, int ldb, long long strideb, int batch_size) {
    if (!a || !b || batch_size <= 0 || stridea <= 0 || strideb <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_somatcopy_core(ordering, trans, rows, cols, alpha, a + ((long long) batch * stridea), lda,
                          b + ((long long) batch * strideb), ldb);
    }
}

FBR_EXPORT void mkl_domatcopy_batch_strided(char ordering, char trans, int rows, int cols, double alpha, const double *a,
                                 int lda, long long stridea, double *b, int ldb, long long strideb,
                                 int batch_size) {
    if (!a || !b || batch_size <= 0 || stridea <= 0 || strideb <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_domatcopy_core(ordering, trans, rows, cols, alpha, a + ((long long) batch * stridea), lda,
                          b + ((long long) batch * strideb), ldb);
    }
}

FBR_EXPORT void mkl_comatcopy_batch_strided(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                 const float _Complex *a, int lda, long long stridea, float _Complex *b, int ldb,
                                 long long strideb, int batch_size) {
    if (!a || !b || batch_size <= 0 || stridea <= 0 || strideb <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_comatcopy_core(ordering, trans, rows, cols, alpha, a + ((long long) batch * stridea), lda,
                          b + ((long long) batch * strideb), ldb);
    }
}

FBR_EXPORT void mkl_zomatcopy_batch_strided(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                 const double _Complex *a, int lda, long long stridea, double _Complex *b, int ldb,
                                 long long strideb, int batch_size) {
    if (!a || !b || batch_size <= 0 || stridea <= 0 || strideb <= 0) {
        return;
    }

    for (int batch = 0; batch < batch_size; batch++) {
        fb_zomatcopy_core(ordering, trans, rows, cols, alpha, a + ((long long) batch * stridea), lda,
                          b + ((long long) batch * strideb), ldb);
    }
}

FBR_EXPORT void mkl_somatadd(char ordering, char transa, char transb, int rows, int cols, float alpha, const float *a, int lda,
                  float beta, const float *b, int ldb, float *c, int ldc) {
    fb_somatadd_core(ordering, transa, transb, rows, cols, alpha, a, lda, beta, b, ldb, c, ldc);
}

FBR_EXPORT void mkl_domatadd(char ordering, char transa, char transb, int rows, int cols, double alpha, const double *a,
                  int lda, double beta, const double *b, int ldb, double *c, int ldc) {
    fb_domatadd_core(ordering, transa, transb, rows, cols, alpha, a, lda, beta, b, ldb, c, ldc);
}

FBR_EXPORT void mkl_comatadd(char ordering, char transa, char transb, int rows, int cols, float _Complex alpha,
                  const float _Complex *a, int lda, float _Complex beta, const float _Complex *b, int ldb,
                  float _Complex *c, int ldc) {
    fb_comatadd_core(ordering, transa, transb, rows, cols, alpha, a, lda, beta, b, ldb, c, ldc);
}

FBR_EXPORT void mkl_zomatadd(char ordering, char transa, char transb, int rows, int cols, double _Complex alpha,
                  const double _Complex *a, int lda, double _Complex beta, const double _Complex *b, int ldb,
                  double _Complex *c, int ldc) {
    fb_zomatadd_core(ordering, transa, transb, rows, cols, alpha, a, lda, beta, b, ldb, c, ldc);
}
