#include "fb_sparse.h"
#include "test_common.h"

#include <stdlib.h>
#include <string.h>

static fb_sparse_mat_t *make_diag_s(float diag_value) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(3 * sizeof(int));
    float *values = (float *)malloc(3 * sizeof(float));
    if (!row_ptr || !col_ind || !values) {
        free(row_ptr);
        free(col_ind);
        free(values);
        return NULL;
    }

    int rp[4] = {0, 1, 2, 3};
    int ci[3] = {0, 1, 2};
    float vs[3] = {diag_value, diag_value, diag_value};
    memcpy(row_ptr, rp, sizeof(rp));
    memcpy(col_ind, ci, sizeof(ci));
    memcpy(values, vs, sizeof(vs));

    fb_sparse_mat_t *mat = NULL;
    fb_sparse_s_create_csr(&mat, 3, 3, 3, row_ptr, col_ind, values);
    return mat;
}

static void test_fb_sparse_structured_get_compression_ratio_returns_half(void) {
    TEST_CASE("fb_sparse_structured_get_compression_ratio returns 0.5 for matrices");

    fb_sparse_mat_t *mat = make_diag_s(1.0F);
    ASSERT_TRUE(mat != NULL, "fb_sparse_structured_get_compression_ratio matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_FLT(fb_sparse_structured_get_compression_ratio(mat), 0.5F, 1.0E-6F,
                  "fb_sparse_structured_get_compression_ratio matrix");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_structured_get_compression_ratio_accepts_null(void) {
    TEST_CASE("fb_sparse_structured_get_compression_ratio accepts NULL");

    ASSERT_EQ_FLT(fb_sparse_structured_get_compression_ratio(NULL), 0.5F, 1.0E-6F,
                  "fb_sparse_structured_get_compression_ratio NULL");
}

int main(void) {
    TEST_SUITE("fb_sparse_structured_get_compression_ratio_basic");
    test_fb_sparse_structured_get_compression_ratio_returns_half();
    test_fb_sparse_structured_get_compression_ratio_accepts_null();
    print_test_summary("fb_sparse_structured_get_compression_ratio_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
