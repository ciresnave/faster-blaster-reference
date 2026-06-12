#include "fb_sparse.h"
#include "test_common.h"

#include <stdlib.h>
#include <string.h>

static fb_sparse_mat_t *make_row_c(void) {
    int *row_ptr = (int *)malloc(2 * sizeof(int));
    int *col_ind = (int *)malloc(4 * sizeof(int));
    float _Complex *values = (float _Complex *)malloc(4 * sizeof(float _Complex));
    if (!row_ptr || !col_ind || !values) {
        free(row_ptr);
        free(col_ind);
        free(values);
        return NULL;
    }

    int rp[2] = {0, 4};
    int ci[4] = {0, 1, 2, 3};
    float _Complex vs[4] = {1.0F, 4.0F, 2.0F, 3.0F};
    memcpy(row_ptr, rp, sizeof(rp));
    memcpy(col_ind, ci, sizeof(ci));
    memcpy(values, vs, sizeof(vs));

    fb_sparse_mat_t *mat = NULL;
    fb_sparse_c_create_csr(&mat, 1, 4, 4, row_ptr, col_ind, values);
    return mat;
}

static void test_fb_sparse_prune_to_2_4_rejects_unsupported_dtype(void) {
    TEST_CASE("fb_sparse_prune_to_2_4 rejects unsupported complex dtype");

    fb_sparse_mat_t *src = make_row_c();
    fb_sparse_mat_t *dst = NULL;

    ASSERT_TRUE(src != NULL, "fb_sparse_prune_to_2_4 complex source created");
    if (!src) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_prune_to_2_4(&dst, src), (int)FB_STATUS_NOT_SUPPORTED,
                  "fb_sparse_prune_to_2_4 unsupported dtype");
    ASSERT_TRUE(dst == NULL, "fb_sparse_prune_to_2_4 leaves output NULL");
    fb_sparse_destroy(src);
}

int main(void) {
    TEST_SUITE("fb_sparse_prune_to_2_4_basic");
    test_fb_sparse_prune_to_2_4_rejects_unsupported_dtype();
    print_test_summary("fb_sparse_prune_to_2_4_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
