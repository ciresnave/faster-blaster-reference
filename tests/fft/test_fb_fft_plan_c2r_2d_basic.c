#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_plan_c2r_2d_executes_bound_transform(void) {
    TEST_CASE("fb_fft_plan_c2r_2d executes a bound backward transform");

    double _Complex in[12] = {0};
    double out[16] = {0.0};
    double max_error = 0.0;

    in[0] = 16.0;

    fb_fft_plan_t *plan = fb_fft_plan_c2r_2d(4, 4, in, out, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_fft_plan_c2r_2d plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS, "fb_fft_plan_c2r_2d execute status");
    for (int index = 0; index < 16; ++index) {
        double error = fabs(out[index] - 1.0);
        if (error > max_error) {
            max_error = error;
        }
    }
    ASSERT_TRUE(max_error < 1e-9, "fb_fft_plan_c2r_2d constant output");
    fb_fft_plan_destroy(plan);
}

static void test_fb_fft_plan_c2r_2d_rejects_invalid_sizes(void) {
    TEST_CASE("fb_fft_plan_c2r_2d rejects invalid sizes");

    ASSERT_TRUE(fb_fft_plan_c2r_2d(0, 4, NULL, NULL, FB_FFT_ESTIMATE) == NULL, "fb_fft_plan_c2r_2d rejects zero rows");
    ASSERT_TRUE(fb_fft_plan_c2r_2d(4, -1, NULL, NULL, FB_FFT_ESTIMATE) == NULL,
                "fb_fft_plan_c2r_2d rejects negative columns");
}

int main(void) {
    TEST_SUITE("fb_fft_plan_c2r_2d_basic");
    test_fb_fft_plan_c2r_2d_executes_bound_transform();
    test_fb_fft_plan_c2r_2d_rejects_invalid_sizes();
    print_test_summary("fb_fft_plan_c2r_2d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
