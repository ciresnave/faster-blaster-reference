#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_histogram_range_basic");

    TEST_CASE("fb_prim_histogram_range bins values by explicit boundaries");
    float input[6] = {-0.1F, 0.2F, 0.8F, 1.5F, 3.5F, 4.0F};
    float boundaries[4] = {0.0F, 1.0F, 2.0F, 4.0F};
    int histogram[3] = {0, 0, 0};
    fb_status_t status = fb_prim_histogram_range(6, input, 4, boundaries, histogram);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_histogram_range status");
    ASSERT_EQ_INT(histogram[0], 2, "fb_prim_histogram_range bin[0]");
    ASSERT_EQ_INT(histogram[1], 1, "fb_prim_histogram_range bin[1]");
    ASSERT_EQ_INT(histogram[2], 1, "fb_prim_histogram_range bin[2]");

    TEST_CASE("fb_prim_histogram_range invalid num_levels and NULL boundaries return invalid");
    status = fb_prim_histogram_range(6, input, 1, boundaries, histogram);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_histogram_range num_levels < 2 invalid");
    status = fb_prim_histogram_range(6, input, 4, NULL, histogram);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_histogram_range NULL boundaries invalid");

    print_test_summary("fb_prim_histogram_range_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
