#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_hermm_expands_conjugate_symmetric_storage(void) {
    TEST_CASE("fb_sparse_hermm expands conjugate symmetric storage");

    int row_ptr[3] = {0, 1, 3};
    int col_ind[3] = {0, 0, 1};
    float _Complex values[3] = {2.0F, 1.0F + (1.0F * _Complex_I), 3.0F};
    fb_sparse_mat_t *mat = NULL;
    float _Complex alpha = 1.0F;
    float _Complex beta = 0.0F;
    float _Complex b[4] = {1.0F, 3.0F, 2.0F, 4.0F};
    float _Complex c[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_sparse_c_create_csr(&mat, 2, 2, 3, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_hermm create");
    ASSERT_EQ_INT((int)fb_sparse_hermm(mat, FB_SPARSE_FILL_LOWER, 2, &alpha, b, 2, &beta, c, 2), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_hermm status");
    ASSERT_EQ_FLT(crealf(c[0]), 5.0F, 1.0E-6F, "fb_sparse_hermm c[0] real");
    ASSERT_EQ_FLT(cimagf(c[0]), -3.0F, 1.0E-6F, "fb_sparse_hermm c[0] imag");
    ASSERT_EQ_FLT(crealf(c[1]), 10.0F, 1.0E-6F, "fb_sparse_hermm c[1] real");
    ASSERT_EQ_FLT(cimagf(c[1]), 1.0F, 1.0E-6F, "fb_sparse_hermm c[1] imag");
    ASSERT_EQ_FLT(crealf(c[2]), 8.0F, 1.0E-6F, "fb_sparse_hermm c[2] real");
    ASSERT_EQ_FLT(cimagf(c[2]), -4.0F, 1.0E-6F, "fb_sparse_hermm c[2] imag");
    ASSERT_EQ_FLT(crealf(c[3]), 14.0F, 1.0E-6F, "fb_sparse_hermm c[3] real");
    ASSERT_EQ_FLT(cimagf(c[3]), 2.0F, 1.0E-6F, "fb_sparse_hermm c[3] imag");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_hermm_rejects_real_dtype(void) {
    TEST_CASE("fb_sparse_hermm rejects real matrices");

    int row_ptr[3] = {0, 1, 2};
    int col_ind[2] = {0, 1};
    float values[2] = {1.0F, 1.0F};
    fb_sparse_mat_t *mat = NULL;
    float _Complex alpha = 1.0F;
    float _Complex beta = 0.0F;
    float _Complex b[4] = {1.0F, 3.0F, 2.0F, 4.0F};
    float _Complex c[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_sparse_s_create_csr(&mat, 2, 2, 2, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_hermm real create");
    ASSERT_EQ_INT((int)fb_sparse_hermm(mat, FB_SPARSE_FILL_LOWER, 2, &alpha, b, 2, &beta, c, 2), (int)FB_STATUS_NOT_SUPPORTED,
                  "fb_sparse_hermm real dtype");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_hermm_basic");
    test_fb_sparse_hermm_expands_conjugate_symmetric_storage();
    test_fb_sparse_hermm_rejects_real_dtype();
    print_test_summary("fb_sparse_hermm_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
