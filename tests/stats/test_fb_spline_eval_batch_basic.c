#include "fb_stats.h"
#include "test_common.h"

#include "test_spline_helpers.h"

static void test_fb_spline_eval_batch_matches_single_eval_contract(void) {
    TEST_CASE("fb_spline_eval_batch returns affine values for batched queries");

    const float query[2] = {0.25f, 1.75f};
    const float expected[2] = {0.25f, 1.75f};
    float output[2] = {0.0f, 0.0f};
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_identity_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create identity linear spline");
    ASSERT_EQ_INT((int)fb_spline_eval_batch(handle, query, output, 2, 99), (int)FB_STATUS_SUCCESS, "fb_spline_eval_batch status");
    assert_float_array_close(output, expected, 2, 1e-6f, "fb_spline_eval_batch output");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy batch spline");
}

static void test_fb_spline_eval_batch_invalid_args(void) {
    TEST_CASE("fb_spline_eval_batch rejects invalid arguments");

    const float query[1] = {0.5f};
    float output[1] = {0.0f};
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_identity_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create identity linear spline");
    ASSERT_EQ_INT((int)fb_spline_eval_batch(handle, query, output, 0, 1), (int)FB_STATUS_INVALID_ARG, "fb_spline_eval_batch rejects non-positive query count");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy batch invalid-arg spline");
}

int main(void) {
    TEST_SUITE("fb_spline_eval_batch basic");
    reset_test_stats();

    test_fb_spline_eval_batch_matches_single_eval_contract();
    test_fb_spline_eval_batch_invalid_args();

    print_test_summary("fb_spline_eval_batch basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}