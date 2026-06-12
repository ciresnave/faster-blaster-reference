#include "sort_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_topk_d_basic");

    TEST_CASE("fb_topk_d returns the largest values in descending order");
    double input[6] = {2.0, 8.0, 1.0, 7.0, 3.0, 9.0};
    double top_values[2] = {0.0, 0.0};
    int top_indices[2] = {0, 0};
    fb_status_t status = fb_topk_d(6, 2, input, top_values, top_indices);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_topk_d status");
    ASSERT_EQ_DBL(top_values[0], 9.0, 1e-12, "fb_topk_d value[0]");
    ASSERT_EQ_INT(top_indices[0], 5, "fb_topk_d index[0]");
    ASSERT_EQ_DBL(top_values[1], 8.0, 1e-12, "fb_topk_d value[1]");
    ASSERT_EQ_INT(top_indices[1], 1, "fb_topk_d index[1]");

    TEST_CASE("fb_topk_d invalid k and NULL output return invalid status");
    status = fb_topk_d(6, 7, input, top_values, top_indices);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_topk_d k greater than n");
    status = fb_topk_d(6, 2, input, NULL, top_indices);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_topk_d NULL values output");

    print_test_summary("fb_topk_d_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
