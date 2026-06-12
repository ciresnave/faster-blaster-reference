#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_min_max_scale_maps_data_into_target_interval(void) {
    TEST_CASE("fb_min_max_scale maps a sample onto the requested interval");

    const float data[3] = {2.0f, 4.0f, 6.0f};
    const float expected[3] = {-1.0f, 0.0f, 1.0f};
    float output[3] = {0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_min_max_scale(data, 3, -1.0f, 1.0f, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_min_max_scale status");
    assert_float_array_close(output, expected, 3, 1e-6f, "fb_min_max_scale output");
}

static void test_fb_min_max_scale_invalid_args(void) {
    TEST_CASE("fb_min_max_scale rejects invalid arguments");

    const float data[3] = {2.0f, 4.0f, 6.0f};
    float output[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_min_max_scale(data, 3, 1.0f, -1.0f, output), (int)FB_STATUS_INVALID_ARG, "fb_min_max_scale rejects invalid output range");
}

int main(void) {
    TEST_SUITE("fb_min_max_scale basic");
    reset_test_stats();

    test_fb_min_max_scale_maps_data_into_target_interval();
    test_fb_min_max_scale_invalid_args();

    print_test_summary("fb_min_max_scale basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}