#include "sort_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_unique_u32_basic");

    TEST_CASE("fb_unique_u32 removes repeated unsigned values");
    uint32_t input[7] = {1U, 1U, 2U, 4U, 4U, 4U, 9U};
    uint32_t output[7] = {0U, 0U, 0U, 0U, 0U, 0U, 0U};
    int output_count = -1;
    fb_status_t status = fb_unique_u32(7, input, output, &output_count);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_unique_u32 status");
    ASSERT_EQ_INT(output_count, 4, "fb_unique_u32 count");
    ASSERT_EQ_INT((int)output[0], 1, "fb_unique_u32 value[0]");
    ASSERT_EQ_INT((int)output[1], 2, "fb_unique_u32 value[1]");
    ASSERT_EQ_INT((int)output[2], 4, "fb_unique_u32 value[2]");
    ASSERT_EQ_INT((int)output[3], 9, "fb_unique_u32 value[3]");

    TEST_CASE("fb_unique_u32 quick return on n = 0 and NULL input is invalid");
    output_count = -1;
    status = fb_unique_u32(0, input, output, &output_count);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_unique_u32 n = 0 status");
    ASSERT_EQ_INT(output_count, 0, "fb_unique_u32 n = 0 count");
    status = fb_unique_u32(3, NULL, output, &output_count);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_unique_u32 NULL input");

    print_test_summary("fb_unique_u32_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
