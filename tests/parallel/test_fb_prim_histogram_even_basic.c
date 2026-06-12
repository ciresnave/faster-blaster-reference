#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_histogram_even_basic");

    TEST_CASE("fb_prim_histogram_even bins in-range values evenly");
    float input[6] = {-0.5F, 0.1F, 0.9F, 1.4F, 2.2F, 3.0F};
    int histogram[3] = {0, 0, 0};
    fb_status_t status = fb_prim_histogram_even(6, input, 3, 0.0F, 3.0F, histogram);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_histogram_even status");
    ASSERT_EQ_INT(histogram[0], 2, "fb_prim_histogram_even bin[0]");
    ASSERT_EQ_INT(histogram[1], 1, "fb_prim_histogram_even bin[1]");
    ASSERT_EQ_INT(histogram[2], 1, "fb_prim_histogram_even bin[2]");

    TEST_CASE("fb_prim_histogram_even invalid n = 0 and num_bins = 0 return invalid");
    status = fb_prim_histogram_even(0, input, 3, 0.0F, 3.0F, histogram);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_histogram_even n = 0 invalid");
    status = fb_prim_histogram_even(6, input, 0, 0.0F, 3.0F, histogram);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_histogram_even num_bins = 0 invalid");

    print_test_summary("fb_prim_histogram_even_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
