#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_csr_to_coo_expands_row_indices(void) {
    TEST_CASE("fb_sparse_csr_to_coo expands row indices");

    int row_ptr[4] = {0, 2, 3, 4};
    int row_ind[4] = {-1, -1, -1, -1};

    ASSERT_EQ_INT((int)fb_sparse_csr_to_coo(3, row_ptr, 4, row_ind), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_csr_to_coo status");
    ASSERT_EQ_INT(row_ind[0], 0, "fb_sparse_csr_to_coo row_ind[0]");
    ASSERT_EQ_INT(row_ind[1], 0, "fb_sparse_csr_to_coo row_ind[1]");
    ASSERT_EQ_INT(row_ind[2], 1, "fb_sparse_csr_to_coo row_ind[2]");
    ASSERT_EQ_INT(row_ind[3], 2, "fb_sparse_csr_to_coo row_ind[3]");
}

static void test_fb_sparse_csr_to_coo_handles_zero_nnz(void) {
    TEST_CASE("fb_sparse_csr_to_coo handles zero nnz");

    int row_ptr[4] = {0, 0, 0, 0};
    int row_ind[1] = {-1};
    ASSERT_EQ_INT((int)fb_sparse_csr_to_coo(3, row_ptr, 0, row_ind), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_csr_to_coo zero nnz status");
    ASSERT_EQ_INT(row_ind[0], -1, "fb_sparse_csr_to_coo zero nnz leaves buffer untouched");
}

int main(void) {
    TEST_SUITE("fb_sparse_csr_to_coo_basic");
    test_fb_sparse_csr_to_coo_expands_row_indices();
    test_fb_sparse_csr_to_coo_handles_zero_nnz();
    print_test_summary("fb_sparse_csr_to_coo_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
