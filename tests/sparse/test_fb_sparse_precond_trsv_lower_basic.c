#include "fb_sparse.h"
#include "test_common.h"

static fb_sparse_mat_t *make_sparse_s_lower_tri(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    float values[3] = {2.0F, 1.0F, 3.0F};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_s_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);
    return status == FB_STATUS_SUCCESS ? mat : NULL;
}

static void test_fb_sparse_precond_trsv_lower_solves_lower_system(void) {
    TEST_CASE("fb_sparse_precond_trsv_lower solves a lower-triangular system");

    fb_sparse_mat_t *mat = make_sparse_s_lower_tri();
    float y[2] = {2.0F, 7.0F};
    float x[2] = {0.0F, 0.0F};

    ASSERT_TRUE(mat != NULL, "fb_sparse_precond_trsv_lower matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_trsv_lower(mat, y, x), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_precond_trsv_lower status");
    ASSERT_EQ_FLT(x[0], 1.0F, 1e-6F, "fb_sparse_precond_trsv_lower x[0]");
    ASSERT_EQ_FLT(x[1], 2.0F, 1e-6F, "fb_sparse_precond_trsv_lower x[1]");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_precond_trsv_lower_rejects_null_rhs(void) {
    TEST_CASE("fb_sparse_precond_trsv_lower rejects NULL RHS");

    fb_sparse_mat_t *mat = make_sparse_s_lower_tri();
    float x[2] = {5.0F, -4.0F};
    float original[2] = {5.0F, -4.0F};

    ASSERT_TRUE(mat != NULL, "fb_sparse_precond_trsv_lower invalid matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_trsv_lower(mat, NULL, x), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_precond_trsv_lower NULL RHS");
    ASSERT_EQ_FLT(x[0], original[0], 1e-6F, "fb_sparse_precond_trsv_lower unchanged[0]");
    ASSERT_EQ_FLT(x[1], original[1], 1e-6F, "fb_sparse_precond_trsv_lower unchanged[1]");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_precond_trsv_lower_basic");
    test_fb_sparse_precond_trsv_lower_solves_lower_system();
    test_fb_sparse_precond_trsv_lower_rejects_null_rhs();
    print_test_summary("fb_sparse_precond_trsv_lower_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
