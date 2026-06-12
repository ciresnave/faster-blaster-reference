#include "sort_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_topk_s_basic");

    TEST_CASE("fb_topk_s returns the largest values in descending order");
    float input[8] = {3.0F, 1.0F, 4.0F, 1.0F, 5.0F, 9.0F, 2.0F, 6.0F};
    float top_values[3] = {0.0F, 0.0F, 0.0F};
    int top_indices[3] = {0, 0, 0};
    fb_status_t status = fb_topk_s(8, 3, input, top_values, top_indices);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_topk_s status");
    ASSERT_EQ_FLT(top_values[0], 9.0F, 1e-6F, "fb_topk_s value[0]");
    ASSERT_EQ_INT(top_indices[0], 5, "fb_topk_s index[0]");
    ASSERT_EQ_FLT(top_values[1], 6.0F, 1e-6F, "fb_topk_s value[1]");
    ASSERT_EQ_INT(top_indices[1], 7, "fb_topk_s index[1]");
    ASSERT_EQ_FLT(top_values[2], 5.0F, 1e-6F, "fb_topk_s value[2]");
    ASSERT_EQ_INT(top_indices[2], 4, "fb_topk_s index[2]");

    TEST_CASE("fb_topk_s invalid k and NULL input return invalid status");
    status = fb_topk_s(8, 0, input, top_values, top_indices);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_topk_s invalid k");
    status = fb_topk_s(8, 2, NULL, top_values, top_indices);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_topk_s NULL input");

    print_test_summary("fb_topk_s_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
