#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_execute_forward_c2c_executes_unbound_plan(void) {
    TEST_CASE("fb_fft_execute_forward_c2c executes an unbound plan");

    double _Complex in[8];
    double _Complex out[8] = {0};
    double max_other = 0.0;

    for (int index = 0; index < 8; ++index) {
        in[index] = 1.0;
    }

    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fb_fft_execute_forward_c2c plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute_forward_c2c(plan, in, out), (int)FB_STATUS_SUCCESS,
                  "fb_fft_execute_forward_c2c status");
    ASSERT_EQ_DBL(creal(out[0]), 8.0, 1e-9, "fb_fft_execute_forward_c2c DC real");
    ASSERT_EQ_DBL(cimag(out[0]), 0.0, 1e-9, "fb_fft_execute_forward_c2c DC imag");
    for (int index = 1; index < 8; ++index) {
        double magnitude = cabs(out[index]);
        if (magnitude > max_other) {
            max_other = magnitude;
        }
    }
    ASSERT_TRUE(max_other < 1e-9, "fb_fft_execute_forward_c2c non-DC bins");
    fb_fft_destroy(plan);
}

static void test_fb_fft_execute_forward_c2c_rejects_invalid_args(void) {
    TEST_CASE("fb_fft_execute_forward_c2c rejects invalid arguments");

    double _Complex in[8] = {0};
    double _Complex out[8] = {0};
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_fft_plan_t *wrong_plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_R2C, FB_FFT_PRECISION_DOUBLE);

    ASSERT_EQ_INT((int)fb_fft_execute_forward_c2c(NULL, in, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_execute_forward_c2c rejects NULL plan");
    ASSERT_TRUE(plan != NULL, "fb_fft_execute_forward_c2c invalid-arg plan created");
    ASSERT_TRUE(wrong_plan != NULL, "fb_fft_execute_forward_c2c wrong-kind plan created");

    if (plan) {
        ASSERT_EQ_INT((int)fb_fft_execute_forward_c2c(plan, NULL, out), (int)FB_STATUS_INVALID_ARG,
                      "fb_fft_execute_forward_c2c rejects NULL input");
        ASSERT_EQ_INT((int)fb_fft_execute_forward_c2c(plan, in, NULL), (int)FB_STATUS_INVALID_ARG,
                      "fb_fft_execute_forward_c2c rejects NULL output");
        fb_fft_destroy(plan);
    }
    if (wrong_plan) {
        ASSERT_EQ_INT((int)fb_fft_execute_forward_c2c(wrong_plan, in, out), (int)FB_STATUS_NOT_SUPPORTED,
                      "fb_fft_execute_forward_c2c rejects wrong plan kind");
        fb_fft_destroy(wrong_plan);
    }
}

int main(void) {
    TEST_SUITE("fb_fft_execute_forward_c2c_basic");
    test_fb_fft_execute_forward_c2c_executes_unbound_plan();
    test_fb_fft_execute_forward_c2c_rejects_invalid_args();
    print_test_summary("fb_fft_execute_forward_c2c_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
