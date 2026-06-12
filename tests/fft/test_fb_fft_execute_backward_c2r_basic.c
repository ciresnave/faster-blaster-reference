#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_execute_backward_c2r_executes_unbound_plan(void) {
    TEST_CASE("fb_fft_execute_backward_c2r executes an unbound plan");

    double _Complex in[5] = {8.0, 0.0, 0.0, 0.0, 0.0};
    double out[8] = {0.0};
    double max_error = 0.0;

    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2R, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fb_fft_execute_backward_c2r plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute_backward_c2r(plan, in, out), (int)FB_STATUS_SUCCESS,
                  "fb_fft_execute_backward_c2r status");
    for (int index = 0; index < 8; ++index) {
        double error = fabs(out[index] - 1.0);
        if (error > max_error) {
            max_error = error;
        }
    }
    ASSERT_TRUE(max_error < 1e-9, "fb_fft_execute_backward_c2r constant output");
    fb_fft_destroy(plan);
}

static void test_fb_fft_execute_backward_c2r_rejects_invalid_args(void) {
    TEST_CASE("fb_fft_execute_backward_c2r rejects invalid arguments");

    double _Complex in[5] = {0.0};
    double out[8] = {0.0};
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2R, FB_FFT_PRECISION_DOUBLE);
    fb_fft_plan_t *wrong_plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);

    ASSERT_EQ_INT((int)fb_fft_execute_backward_c2r(NULL, in, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_execute_backward_c2r rejects NULL plan");
    ASSERT_TRUE(plan != NULL, "fb_fft_execute_backward_c2r invalid-arg plan created");
    ASSERT_TRUE(wrong_plan != NULL, "fb_fft_execute_backward_c2r wrong-kind plan created");

    if (plan) {
        ASSERT_EQ_INT((int)fb_fft_execute_backward_c2r(plan, NULL, out), (int)FB_STATUS_INVALID_ARG,
                      "fb_fft_execute_backward_c2r rejects NULL input");
        ASSERT_EQ_INT((int)fb_fft_execute_backward_c2r(plan, in, NULL), (int)FB_STATUS_INVALID_ARG,
                      "fb_fft_execute_backward_c2r rejects NULL output");
        fb_fft_destroy(plan);
    }
    if (wrong_plan) {
        ASSERT_EQ_INT((int)fb_fft_execute_backward_c2r(wrong_plan, in, out), (int)FB_STATUS_NOT_SUPPORTED,
                      "fb_fft_execute_backward_c2r rejects wrong plan kind");
        fb_fft_destroy(wrong_plan);
    }
}

int main(void) {
    TEST_SUITE("fb_fft_execute_backward_c2r_basic");
    test_fb_fft_execute_backward_c2r_executes_unbound_plan();
    test_fb_fft_execute_backward_c2r_rejects_invalid_args();
    print_test_summary("fb_fft_execute_backward_c2r_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
