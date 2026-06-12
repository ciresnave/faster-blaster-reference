/*
 * test_fb_fft_set_normalise_basic.c - Tests fb_fft_set_normalise
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_rejects_null_plan(void) {
    TEST_CASE("rejects a NULL plan");

    ASSERT_EQ_INT((int)fb_fft_set_normalise(NULL, FB_FFT_NORMALISE_FULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_set_normalise rejects NULL plan");
}

static void test_full_normalise_changes_backward_scale(void) {
    TEST_CASE("full normalisation changes backward scaling");

    double _Complex spectrum[8] = {cset(8.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0),
                                   cset(0.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0)};
    double _Complex out[8] = {0};
    fb_fft_plan_t *plan = fb_fft_plan_c2c_1d(8, NULL, NULL, FB_FFT_BACKWARD, FB_FFT_ESTIMATE);

    ASSERT_TRUE(plan != NULL, "fb_fft_set_normalise backward plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_set_normalise(plan, FB_FFT_NORMALISE_FULL), (int)FB_STATUS_SUCCESS,
                  "fb_fft_set_normalise accepts full normalisation");
    ASSERT_EQ_INT((int)fb_fft_execute_c2c(plan, spectrum, out), (int)FB_STATUS_SUCCESS,
                  "backward transform with full normalisation succeeds");
    for (int index = 0; index < 8; ++index) {
        ASSERT_EQ_DBL(creal(out[index]), 1.0, 1e-9, "full normalisation restores unit real samples");
        ASSERT_EQ_DBL(cimag(out[index]), 0.0, 1e-9, "full normalisation keeps the imaginary part zero");
    }

    ASSERT_EQ_INT((int)fb_fft_set_normalise(plan, FB_FFT_NORMALISE_NONE), (int)FB_STATUS_SUCCESS,
                  "fb_fft_set_normalise accepts a later mode change");
    ASSERT_EQ_INT((int)fb_fft_execute_c2c(plan, spectrum, out), (int)FB_STATUS_SUCCESS,
                  "backward transform with no normalisation succeeds");
    for (int index = 0; index < 8; ++index) {
        ASSERT_EQ_DBL(creal(out[index]), 8.0, 1e-9, "disabling normalisation restores the unscaled inverse");
        ASSERT_EQ_DBL(cimag(out[index]), 0.0, 1e-9, "unscaled inverse keeps the imaginary part zero");
    }

    fb_fft_plan_destroy(plan);
}

static void test_ortho_changes_forward_scale(void) {
    TEST_CASE("orthonormal mode changes forward scaling");

    double _Complex input[4] = {cset(1.0, 0.0), cset(1.0, 0.0), cset(1.0, 0.0), cset(1.0, 0.0)};
    double _Complex out[4] = {0};
    fb_fft_plan_t *plan = fb_fft_plan_c2c_1d(4, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);

    ASSERT_TRUE(plan != NULL, "fb_fft_set_normalise forward plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_set_normalise(plan, FB_FFT_NORMALISE_ORTHO), (int)FB_STATUS_SUCCESS,
                  "fb_fft_set_normalise accepts orthonormal mode");
    ASSERT_EQ_INT((int)fb_fft_execute_c2c(plan, input, out), (int)FB_STATUS_SUCCESS,
                  "forward transform with orthonormal mode succeeds");
    ASSERT_EQ_DBL(creal(out[0]), 2.0, 1e-9, "orthonormal forward mode scales DC by sqrt(n)");
    ASSERT_EQ_DBL(cimag(out[0]), 0.0, 1e-9, "orthonormal forward mode keeps DC imaginary part zero");
    for (int index = 1; index < 4; ++index) {
        ASSERT_TRUE(cabs(out[index]) < 1e-9, "orthonormal forward mode suppresses non-DC bins");
    }

    fb_fft_plan_destroy(plan);
}

int main(void) {
    TEST_SUITE("fb_fft_set_normalise_basic");
    test_rejects_null_plan();
    test_full_normalise_changes_backward_scale();
    test_ortho_changes_forward_scale();
    print_test_summary("fb_fft_set_normalise_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
