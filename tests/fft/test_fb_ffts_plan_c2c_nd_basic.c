#include "fb_fft.h"
#include "test_common.h"

static void test_fb_ffts_plan_c2c_nd_executes_2d_transform(void) {
    TEST_CASE("fb_ffts_plan_c2c_nd executes a bound 2D transform");

    int sizes[2] = {4, 4};
    float _Complex in[16];
    float _Complex out[16] = {0};
    float max_non_dc = 0.0F;

    for (int index = 0; index < 16; ++index) {
        in[index] = 1.0F;
    }

    fb_fft_plan_t *plan = fb_ffts_plan_c2c_nd(2, sizes, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_ffts_plan_c2c_nd 2D plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS, "fb_ffts_plan_c2c_nd 2D execute status");
    ASSERT_TRUE(fabsf(crealf(out[0]) - 16.0F) < 1e-5F, "fb_ffts_plan_c2c_nd 2D DC real coefficient");
    ASSERT_TRUE(fabsf(cimagf(out[0])) < 1e-5F, "fb_ffts_plan_c2c_nd 2D DC imaginary coefficient");
    for (int index = 1; index < 16; ++index) {
        float magnitude = cabsf(out[index]);
        if (magnitude > max_non_dc) {
            max_non_dc = magnitude;
        }
    }
    ASSERT_TRUE(max_non_dc < 1e-5F, "fb_ffts_plan_c2c_nd 2D non-DC coefficients vanish");
    fb_fft_plan_destroy(plan);
}

static void test_fb_ffts_plan_c2c_nd_executes_3d_transform(void) {
    TEST_CASE("fb_ffts_plan_c2c_nd executes a bound 3D transform");

    int sizes[3] = {2, 2, 2};
    float _Complex in[8];
    float _Complex out[8] = {0};
    float max_non_dc = 0.0F;

    for (int index = 0; index < 8; ++index) {
        in[index] = 1.0F;
    }

    fb_fft_plan_t *plan = fb_ffts_plan_c2c_nd(3, sizes, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_ffts_plan_c2c_nd 3D plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS, "fb_ffts_plan_c2c_nd 3D execute status");
    ASSERT_TRUE(fabsf(crealf(out[0]) - 8.0F) < 1e-5F, "fb_ffts_plan_c2c_nd 3D DC real coefficient");
    ASSERT_TRUE(fabsf(cimagf(out[0])) < 1e-5F, "fb_ffts_plan_c2c_nd 3D DC imaginary coefficient");
    for (int index = 1; index < 8; ++index) {
        float magnitude = cabsf(out[index]);
        if (magnitude > max_non_dc) {
            max_non_dc = magnitude;
        }
    }
    ASSERT_TRUE(max_non_dc < 1e-5F, "fb_ffts_plan_c2c_nd 3D non-DC coefficients vanish");
    fb_fft_plan_destroy(plan);
}

static void test_fb_ffts_plan_c2c_nd_rejects_invalid_sizes(void) {
    TEST_CASE("fb_ffts_plan_c2c_nd rejects invalid sizes");

    int invalid_sizes[2] = {4, 0};
    int too_many_sizes[9] = {1, 1, 1, 1, 1, 1, 1, 1, 1};

    ASSERT_TRUE(fb_ffts_plan_c2c_nd(0, invalid_sizes, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "fb_ffts_plan_c2c_nd rejects zero dimensions");
    ASSERT_TRUE(fb_ffts_plan_c2c_nd(2, NULL, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "fb_ffts_plan_c2c_nd rejects NULL sizes");
    ASSERT_TRUE(fb_ffts_plan_c2c_nd(2, invalid_sizes, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "fb_ffts_plan_c2c_nd rejects zero axis length");
    ASSERT_TRUE(fb_ffts_plan_c2c_nd(9, too_many_sizes, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "fb_ffts_plan_c2c_nd rejects dimensions above the supported limit");
}

int main(void) {
    TEST_SUITE("fb_ffts_plan_c2c_nd_basic");
    test_fb_ffts_plan_c2c_nd_executes_2d_transform();
    test_fb_ffts_plan_c2c_nd_executes_3d_transform();
    test_fb_ffts_plan_c2c_nd_rejects_invalid_sizes();
    print_test_summary("fb_ffts_plan_c2c_nd_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
