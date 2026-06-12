#include "fb_fft.h"
#include "test_common.h"

static fb_fft_plan_t *make_plan(void) {
    return fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
}

static void test_fb_fft_set_normalization_valid_modes(void) {
    TEST_CASE("fb_fft_set_normalization accepts the defined normalization modes");

    fb_fft_plan_t *plan = make_plan();
    ASSERT_TRUE(plan != NULL, "plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_set_normalization(plan, FB_FFT_NORMALISE_NONE),
                  (int)FB_STATUS_SUCCESS, "fb_fft_set_normalization NONE");
    ASSERT_EQ_INT((int)fb_fft_set_normalization(plan, FB_FFT_NORMALISE_FULL),
                  (int)FB_STATUS_SUCCESS, "fb_fft_set_normalization FULL");
    ASSERT_EQ_INT((int)fb_fft_set_normalization(plan, FB_FFT_NORMALISE_ORTHO),
                  (int)FB_STATUS_SUCCESS, "fb_fft_set_normalization ORTHO");
    fb_fft_destroy(plan);
}

static void test_fb_fft_set_normalization_invalid_args(void) {
    TEST_CASE("fb_fft_set_normalization rejects NULL plans and invalid modes");

    fb_fft_plan_t *plan = make_plan();
    ASSERT_TRUE(plan != NULL, "plan created for invalid-mode test");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_set_normalization(NULL, FB_FFT_NORMALISE_FULL),
                  (int)FB_STATUS_INVALID_ARG, "fb_fft_set_normalization NULL plan");
    ASSERT_EQ_INT((int)fb_fft_set_normalization(plan, -1), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_set_normalization negative mode");
    ASSERT_EQ_INT((int)fb_fft_set_normalization(plan, FB_FFT_NORMALISE_ORTHO + 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_fft_set_normalization out-of-range mode");
    fb_fft_destroy(plan);
}

int main(void) {
    TEST_SUITE("fb_fft_set_normalization_basic");
    test_fb_fft_set_normalization_valid_modes();
    test_fb_fft_set_normalization_invalid_args();
    print_test_summary("fb_fft_set_normalization_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}