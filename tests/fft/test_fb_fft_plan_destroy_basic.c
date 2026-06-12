#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_plan_destroy_accepts_null_plan(void) {
    TEST_CASE("fb_fft_plan_destroy accepts NULL plan");

    fb_fft_plan_destroy(NULL);
    ASSERT_TRUE(1, "fb_fft_plan_destroy NULL plan");
}

static void test_fb_fft_plan_destroy_releases_bound_and_unbound_plans(void) {
    TEST_CASE("fb_fft_plan_destroy releases bound and unbound plans");

    double _Complex in[4] = {1.0, 0.0, 0.0, 0.0};
    double _Complex out[4] = {0};
    fb_fft_plan_t *bound_plan = fb_fft_plan_c2c_1d(4, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    fb_fft_plan_t *unbound_plan = fb_fft_plan_c2c_1d(4, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);

    ASSERT_TRUE(bound_plan != NULL, "fb_fft_plan_destroy bound plan created");
    ASSERT_TRUE(unbound_plan != NULL, "fb_fft_plan_destroy unbound plan created");

    fb_fft_plan_destroy(bound_plan);
    fb_fft_plan_destroy(unbound_plan);
    ASSERT_TRUE(1, "fb_fft_plan_destroy completed");
}

int main(void) {
    TEST_SUITE("fb_fft_plan_destroy_basic");
    test_fb_fft_plan_destroy_accepts_null_plan();
    test_fb_fft_plan_destroy_releases_bound_and_unbound_plans();
    print_test_summary("fb_fft_plan_destroy_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}