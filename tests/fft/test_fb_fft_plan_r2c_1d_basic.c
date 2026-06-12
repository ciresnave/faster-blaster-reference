#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_plan_r2c_1d_executes_bound_transform(void) {
    TEST_CASE("fb_fft_plan_r2c_1d executes a bound forward transform");

    double in[8] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double _Complex out[5] = {0};
    double max_error = 0.0;

    fb_fft_plan_t *plan = fb_fft_plan_r2c_1d(8, in, out, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_fft_plan_r2c_1d plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS,
                  "fb_fft_plan_r2c_1d execute status");
    for (int index = 0; index < 5; ++index) {
        double real_error = fabs(creal(out[index]) - 1.0);
        double imag_error = fabs(cimag(out[index]));
        double total_error = real_error > imag_error ? real_error : imag_error;
        if (total_error > max_error) {
            max_error = total_error;
        }
    }
    ASSERT_TRUE(max_error < 1e-9, "fb_fft_plan_r2c_1d one-sided spectrum");
    fb_fft_plan_destroy(plan);
}

static void test_fb_fft_plan_r2c_1d_rejects_invalid_sizes(void) {
    TEST_CASE("fb_fft_plan_r2c_1d rejects invalid sizes");

    ASSERT_TRUE(fb_fft_plan_r2c_1d(0, NULL, NULL, FB_FFT_ESTIMATE) == NULL,
                "fb_fft_plan_r2c_1d rejects zero length");
    ASSERT_TRUE(fb_fft_plan_r2c_1d(-8, NULL, NULL, FB_FFT_ESTIMATE) == NULL,
                "fb_fft_plan_r2c_1d rejects negative length");
}

int main(void) {
    TEST_SUITE("fb_fft_plan_r2c_1d_basic");
    test_fb_fft_plan_r2c_1d_executes_bound_transform();
    test_fb_fft_plan_r2c_1d_rejects_invalid_sizes();
    print_test_summary("fb_fft_plan_r2c_1d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
