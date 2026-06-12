#include "sort_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_argsort_d_basic");

    TEST_CASE("fb_argsort_d returns indices that sort duplicate double values");
    double input[5] = {2.0, -1.0, 7.0, -1.0, 4.0};
    int indices[5] = {0, 0, 0, 0, 0};
    int seen[5] = {0, 0, 0, 0, 0};
    fb_status_t status = fb_argsort_d(5, input, indices);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_argsort_d status");
    for (int index = 0; index < 5; index++) {
        ASSERT_TRUE(indices[index] >= 0 && indices[index] < 5, "fb_argsort_d index range");
        seen[indices[index]]++;
    }
    if (input[indices[1]] < input[indices[0]] || input[indices[2]] < input[indices[1]] ||
        input[indices[3]] < input[indices[2]] || input[indices[4]] < input[indices[3]]) {
        fail_message("fb_argsort_d returns error on unsorted projected values");
    }
    ASSERT_EQ_DBL(input[indices[0]], -1.0, 1e-12, "fb_argsort_d projected[0]");
    ASSERT_EQ_DBL(input[indices[1]], -1.0, 1e-12, "fb_argsort_d projected[1]");
    ASSERT_EQ_DBL(input[indices[2]], 2.0, 1e-12, "fb_argsort_d projected[2]");
    ASSERT_EQ_DBL(input[indices[3]], 4.0, 1e-12, "fb_argsort_d projected[3]");
    ASSERT_EQ_DBL(input[indices[4]], 7.0, 1e-12, "fb_argsort_d projected[4]");
    ASSERT_EQ_INT(seen[0], 1, "fb_argsort_d permutation includes index 0");
    ASSERT_EQ_INT(seen[1], 1, "fb_argsort_d permutation includes index 1");
    ASSERT_EQ_INT(seen[2], 1, "fb_argsort_d permutation includes index 2");
    ASSERT_EQ_INT(seen[3], 1, "fb_argsort_d permutation includes index 3");
    ASSERT_EQ_INT(seen[4], 1, "fb_argsort_d permutation includes index 4");

    TEST_CASE("fb_argsort_d quick return on single element");
    double singleton[1] = {12.0};
    int singleton_index[1] = {-1};
    status = fb_argsort_d(1, singleton, singleton_index);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_argsort_d singleton status");
    ASSERT_EQ_INT(singleton_index[0], 0, "fb_argsort_d singleton index");

    print_test_summary("fb_argsort_d_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
