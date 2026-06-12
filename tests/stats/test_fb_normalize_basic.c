#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_normalize_maps_legacy_norm_kinds(void) {
    TEST_CASE("fb_normalize maps legacy norm kinds onto the unified implementation");

    const float input_l1[3] = {-1.0f, 2.0f, -3.0f};
    const float expected_l1[3] = {-1.0f / 6.0f, 2.0f / 6.0f, -3.0f / 6.0f};
    const float input_l2[3] = {3.0f, 4.0f, 0.0f};
    const float expected_l2[3] = {0.6f, 0.8f, 0.0f};
    const float input_max[4] = {-2.0f, 1.0f, 4.0f, -3.0f};
    const float expected_max[4] = {-0.5f, 0.25f, 1.0f, -0.75f};
    float output_l1[3] = {0.0f, 0.0f, 0.0f};
    float output_l2[3] = {0.0f, 0.0f, 0.0f};
    float output_max[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_normalize(input_l1, 3, 1, output_l1), (int)FB_STATUS_SUCCESS, "fb_normalize L1 status");
    assert_float_array_close(output_l1, expected_l1, 3, 1e-6f, "fb_normalize L1 output");

    ASSERT_EQ_INT((int)fb_normalize(input_l2, 3, 2, output_l2), (int)FB_STATUS_SUCCESS, "fb_normalize L2 status");
    assert_float_array_close(output_l2, expected_l2, 3, 1e-6f, "fb_normalize L2 output");

    ASSERT_EQ_INT((int)fb_normalize(input_max, 4, 3, output_max), (int)FB_STATUS_SUCCESS, "fb_normalize max status");
    assert_float_array_close(output_max, expected_max, 4, 1e-6f, "fb_normalize max output");
}

static void test_fb_normalize_invalid_args(void) {
    TEST_CASE("fb_normalize rejects unsupported norms");

    const float input[3] = {1.0f, 2.0f, 3.0f};
    float output[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_normalize(input, 3, 99, output), (int)FB_STATUS_INVALID_ARG, "fb_normalize rejects unknown norm type");
}

int main(void) {
    TEST_SUITE("fb_normalize basic");
    reset_test_stats();

    test_fb_normalize_maps_legacy_norm_kinds();
    test_fb_normalize_invalid_args();

    print_test_summary("fb_normalize basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}