#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_coo_to_csr_builds_row_pointers(void) {
    TEST_CASE("fb_sparse_coo_to_csr builds row pointers");

    int row_ind[4] = {0, 0, 1, 2};
    int col_ind[4] = {0, 2, 1, 2};
    int row_ptr[4] = {-1, -1, -1, -1};

    ASSERT_EQ_INT((int)fb_sparse_coo_to_csr(3, 4, row_ind, col_ind, row_ptr), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_coo_to_csr status");
    ASSERT_EQ_INT(row_ptr[0], 0, "fb_sparse_coo_to_csr row_ptr[0]");
    ASSERT_EQ_INT(row_ptr[1], 2, "fb_sparse_coo_to_csr row_ptr[1]");
    ASSERT_EQ_INT(row_ptr[2], 3, "fb_sparse_coo_to_csr row_ptr[2]");
    ASSERT_EQ_INT(row_ptr[3], 4, "fb_sparse_coo_to_csr row_ptr[3]");
}

static void test_fb_sparse_coo_to_csr_handles_zero_nnz(void) {
    TEST_CASE("fb_sparse_coo_to_csr handles zero nnz");

    int row_ptr[4] = {-1, -1, -1, -1};
    ASSERT_EQ_INT((int)fb_sparse_coo_to_csr(3, 0, NULL, NULL, row_ptr), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_coo_to_csr zero nnz status");
    ASSERT_EQ_INT(row_ptr[0], 0, "fb_sparse_coo_to_csr zero nnz row_ptr[0]");
    ASSERT_EQ_INT(row_ptr[1], 0, "fb_sparse_coo_to_csr zero nnz row_ptr[1]");
    ASSERT_EQ_INT(row_ptr[2], 0, "fb_sparse_coo_to_csr zero nnz row_ptr[2]");
    ASSERT_EQ_INT(row_ptr[3], 0, "fb_sparse_coo_to_csr zero nnz row_ptr[3]");
}

int main(void) {
    TEST_SUITE("fb_sparse_coo_to_csr_basic");
    test_fb_sparse_coo_to_csr_builds_row_pointers();
    test_fb_sparse_coo_to_csr_handles_zero_nnz();
    print_test_summary("fb_sparse_coo_to_csr_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
