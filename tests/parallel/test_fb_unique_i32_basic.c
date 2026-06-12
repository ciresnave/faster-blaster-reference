#include "sort_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_unique_i32_basic");

    TEST_CASE("fb_unique_i32 removes repeated signed values");
    int32_t input[7] = {-4, -4, -1, 0, 0, 3, 3};
    int32_t output[7] = {0, 0, 0, 0, 0, 0, 0};
    int output_count = -1;
    fb_status_t status = fb_unique_i32(7, input, output, &output_count);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_unique_i32 status");
    ASSERT_EQ_INT(output_count, 4, "fb_unique_i32 count");
    ASSERT_EQ_INT((int)output[0], -4, "fb_unique_i32 value[0]");
    ASSERT_EQ_INT((int)output[1], -1, "fb_unique_i32 value[1]");
    ASSERT_EQ_INT((int)output[2], 0, "fb_unique_i32 value[2]");
    ASSERT_EQ_INT((int)output[3], 3, "fb_unique_i32 value[3]");

    TEST_CASE("fb_unique_i32 quick return on n = 0 and NULL output is invalid");
    output_count = -1;
    status = fb_unique_i32(0, input, output, &output_count);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_unique_i32 n = 0 status");
    ASSERT_EQ_INT(output_count, 0, "fb_unique_i32 n = 0 count");
    status = fb_unique_i32(3, input, NULL, &output_count);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_unique_i32 NULL output");

    print_test_summary("fb_unique_i32_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
