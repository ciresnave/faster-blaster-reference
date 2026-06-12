#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_plan_r2c_3d_executes_bound_transform(void) {
    TEST_CASE("fb_fft_plan_r2c_3d executes a bound forward transform");

    double in[16] = {
        1.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0,
    };
    double _Complex out[12] = {0};
    int all_finite = 1;

    fb_fft_plan_t *plan = fb_fft_plan_r2c_3d(2, 2, 4, in, out, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_fft_plan_r2c_3d plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS,
                  "fb_fft_plan_r2c_3d execute status");
    for (int index = 0; index < 12; ++index) {
        if (!isfinite(creal(out[index])) || !isfinite(cimag(out[index]))) {
            all_finite = 0;
        }
    }
    ASSERT_TRUE(fabs(creal(out[0]) - 1.0) < 1e-9, "fb_fft_plan_r2c_3d DC real coefficient");
    ASSERT_TRUE(fabs(cimag(out[0])) < 1e-9, "fb_fft_plan_r2c_3d DC imaginary coefficient");
    ASSERT_TRUE(all_finite, "fb_fft_plan_r2c_3d output is finite");
    fb_fft_plan_destroy(plan);
}

static void test_fb_fft_plan_r2c_3d_rejects_invalid_sizes(void) {
    TEST_CASE("fb_fft_plan_r2c_3d rejects invalid sizes");

    ASSERT_TRUE(fb_fft_plan_r2c_3d(0, 2, 4, NULL, NULL, FB_FFT_ESTIMATE) == NULL,
                "fb_fft_plan_r2c_3d rejects zero depth");
    ASSERT_TRUE(fb_fft_plan_r2c_3d(2, -1, 4, NULL, NULL, FB_FFT_ESTIMATE) == NULL,
                "fb_fft_plan_r2c_3d rejects negative rows");
    ASSERT_TRUE(fb_fft_plan_r2c_3d(2, 2, 0, NULL, NULL, FB_FFT_ESTIMATE) == NULL,
                "fb_fft_plan_r2c_3d rejects zero columns");
}

int main(void) {
    TEST_SUITE("fb_fft_plan_r2c_3d_basic");
    test_fb_fft_plan_r2c_3d_executes_bound_transform();
    test_fb_fft_plan_r2c_3d_rejects_invalid_sizes();
    print_test_summary("fb_fft_plan_r2c_3d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
