#include "fb_prim.h"
#include "test_common.h"

#include <stdint.h>

int main(void) {
    TEST_SUITE("fb_prim_radix_sort_basic");

    TEST_CASE("fb_prim_radix_sort sorts unsigned integers without mutating input");
    uint32_t input[6] = {9U, 1U, 0U, 7U, 3U, 3U};
    uint32_t output[6] = {0U, 0U, 0U, 0U, 0U, 0U};
    fb_status_t status = fb_prim_radix_sort(6, input, output, 0, 32);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_radix_sort status");
    ASSERT_EQ_INT((int)output[0], 0, "fb_prim_radix_sort out[0]");
    ASSERT_EQ_INT((int)output[1], 1, "fb_prim_radix_sort out[1]");
    ASSERT_EQ_INT((int)output[2], 3, "fb_prim_radix_sort out[2]");
    ASSERT_EQ_INT((int)output[3], 3, "fb_prim_radix_sort out[3]");
    ASSERT_EQ_INT((int)output[4], 7, "fb_prim_radix_sort out[4]");
    ASSERT_EQ_INT((int)output[5], 9, "fb_prim_radix_sort out[5]");
    ASSERT_EQ_INT((int)input[0], 9, "fb_prim_radix_sort input[0] preserved");
    ASSERT_EQ_INT((int)input[2], 0, "fb_prim_radix_sort input[2] preserved");

    TEST_CASE("fb_prim_radix_sort invalid n = 0 and NULL output return invalid");
    status = fb_prim_radix_sort(0, input, output, 0, 32);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_radix_sort n = 0 invalid");
    status = fb_prim_radix_sort(6, input, NULL, 0, 32);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_radix_sort NULL output invalid");

    print_test_summary("fb_prim_radix_sort_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
