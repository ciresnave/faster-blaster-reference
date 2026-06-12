#include "sort_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_argsort_s_basic");

    TEST_CASE("fb_argsort_s returns indices that sort duplicate float values");
    float input[5] = {3.0F, 1.0F, 4.0F, 1.0F, 5.0F};
    int indices[5] = {0, 0, 0, 0, 0};
    int seen[5] = {0, 0, 0, 0, 0};
    fb_status_t status = fb_argsort_s(5, input, indices);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_argsort_s status");
    for (int index = 0; index < 5; index++) {
        ASSERT_TRUE(indices[index] >= 0 && indices[index] < 5, "fb_argsort_s index range");
        seen[indices[index]]++;
    }
    if (input[indices[1]] < input[indices[0]] || input[indices[2]] < input[indices[1]] ||
        input[indices[3]] < input[indices[2]] || input[indices[4]] < input[indices[3]]) {
        fail_message("fb_argsort_s returns error on unsorted projected values");
    }
    ASSERT_EQ_FLT(input[indices[0]], 1.0F, 1e-6F, "fb_argsort_s projected[0]");
    ASSERT_EQ_FLT(input[indices[1]], 1.0F, 1e-6F, "fb_argsort_s projected[1]");
    ASSERT_EQ_FLT(input[indices[2]], 3.0F, 1e-6F, "fb_argsort_s projected[2]");
    ASSERT_EQ_FLT(input[indices[3]], 4.0F, 1e-6F, "fb_argsort_s projected[3]");
    ASSERT_EQ_FLT(input[indices[4]], 5.0F, 1e-6F, "fb_argsort_s projected[4]");
    ASSERT_EQ_INT(seen[0], 1, "fb_argsort_s permutation includes index 0");
    ASSERT_EQ_INT(seen[1], 1, "fb_argsort_s permutation includes index 1");
    ASSERT_EQ_INT(seen[2], 1, "fb_argsort_s permutation includes index 2");
    ASSERT_EQ_INT(seen[3], 1, "fb_argsort_s permutation includes index 3");
    ASSERT_EQ_INT(seen[4], 1, "fb_argsort_s permutation includes index 4");

    TEST_CASE("fb_argsort_s quick return on single element");
    float singleton[1] = {8.0F};
    int singleton_index[1] = {-1};
    status = fb_argsort_s(1, singleton, singleton_index);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_argsort_s singleton status");
    ASSERT_EQ_INT(singleton_index[0], 0, "fb_argsort_s singleton index");

    print_test_summary("fb_argsort_s_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
