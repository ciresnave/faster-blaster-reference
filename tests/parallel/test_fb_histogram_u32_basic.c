#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_histogram_u32_counts_only_in_range_bins(void) {
    TEST_CASE("fb_histogram_u32 counts integer bins within the declared range");

    const uint32_t x[6] = {0u, 1u, 1u, 2u, 4u, 7u};
    uint64_t bins[4] = {0, 0, 0, 0};

    ASSERT_EQ_INT((int)fb_histogram_u32(6, x, 4, bins),
                  (int)FB_STATUS_SUCCESS,
                  "fb_histogram_u32 status");
    ASSERT_EQ_INT((int)bins[0], 1, "fb_histogram_u32 bin 0");
    ASSERT_EQ_INT((int)bins[1], 2, "fb_histogram_u32 bin 1");
    ASSERT_EQ_INT((int)bins[2], 1, "fb_histogram_u32 bin 2");
    ASSERT_EQ_INT((int)bins[3], 0, "fb_histogram_u32 bin 3");
}

static void test_fb_histogram_u32_invalid_args(void) {
    TEST_CASE("fb_histogram_u32 rejects invalid arguments");

    const uint32_t x[1] = {0u};

    ASSERT_EQ_INT((int)fb_histogram_u32(1, x, 1, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_histogram_u32 rejects null bins");
}

int main(void) {
    TEST_SUITE("fb_histogram_u32 basic");
    reset_test_stats();

    test_fb_histogram_u32_counts_only_in_range_bins();
    test_fb_histogram_u32_invalid_args();

    print_test_summary("fb_histogram_u32 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}