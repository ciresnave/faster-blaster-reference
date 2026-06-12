#include "fb_fft.h"
#include "test_common.h"

static void test_fb_ffts_plan_c2r_3d_executes_bound_transform(void) {
    TEST_CASE("fb_ffts_plan_c2r_3d executes a bound backward transform");

    float _Complex in[12] = {0};
    float out[16] = {0.0F};
    float max_error = 0.0F;

    in[0] = 16.0F;

    fb_fft_plan_t *plan = fb_ffts_plan_c2r_3d(2, 2, 4, in, out, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_ffts_plan_c2r_3d plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS, "fb_ffts_plan_c2r_3d execute status");
    for (int index = 0; index < 16; ++index) {
        float error = fabsf(out[index] - 1.0F);
        if (error > max_error) {
            max_error = error;
        }
    }
    ASSERT_TRUE(max_error < 1e-5F, "fb_ffts_plan_c2r_3d constant output");
    fb_fft_plan_destroy(plan);
}

static void test_fb_ffts_plan_c2r_3d_rejects_invalid_sizes(void) {
    TEST_CASE("fb_ffts_plan_c2r_3d rejects invalid sizes");

    ASSERT_TRUE(fb_ffts_plan_c2r_3d(0, 2, 4, NULL, NULL, FB_FFT_ESTIMATE) == NULL,
                "fb_ffts_plan_c2r_3d rejects zero depth");
    ASSERT_TRUE(fb_ffts_plan_c2r_3d(2, -1, 4, NULL, NULL, FB_FFT_ESTIMATE) == NULL,
                "fb_ffts_plan_c2r_3d rejects negative rows");
    ASSERT_TRUE(fb_ffts_plan_c2r_3d(2, 2, 0, NULL, NULL, FB_FFT_ESTIMATE) == NULL,
                "fb_ffts_plan_c2r_3d rejects zero columns");
}

int main(void) {
    TEST_SUITE("fb_ffts_plan_c2r_3d_basic");
    test_fb_ffts_plan_c2r_3d_executes_bound_transform();
    test_fb_ffts_plan_c2r_3d_rejects_invalid_sizes();
    print_test_summary("fb_ffts_plan_c2r_3d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
