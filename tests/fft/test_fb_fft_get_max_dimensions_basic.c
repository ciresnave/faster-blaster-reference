#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_get_max_dimensions_returns_three(void) {
    TEST_CASE("fb_fft_get_max_dimensions reports the reference limit");

    ASSERT_EQ_INT(fb_fft_get_max_dimensions(), 3, "fb_fft_get_max_dimensions value");
}

static void test_fb_fft_get_max_dimensions_is_stable(void) {
    TEST_CASE("fb_fft_get_max_dimensions is stable across repeated calls");

    int first = fb_fft_get_max_dimensions();
    int second = fb_fft_get_max_dimensions();
    int third = fb_fft_get_max_dimensions();

    ASSERT_EQ_INT(first, 3, "fb_fft_get_max_dimensions first call");
    ASSERT_EQ_INT(second, first, "fb_fft_get_max_dimensions second call matches");
    ASSERT_EQ_INT(third, first, "fb_fft_get_max_dimensions third call matches");
    ASSERT_TRUE(first >= 1, "fb_fft_get_max_dimensions lower bound");
}

static void test_fb_fft_get_max_dimensions_matches_nd_plan_support(void) {
    TEST_CASE("fb_fft_get_max_dimensions matches the bound ND plan limit");

    int max_dims = fb_fft_get_max_dimensions();
    int sizes[3] = {2, 2, 2};
    double _Complex in[8];
    double _Complex out[8] = {0};
    double max_non_dc = 0.0;

    for (int index = 0; index < 8; ++index) {
        in[index] = 1.0;
    }

    ASSERT_EQ_INT(max_dims, 3, "fb_fft_get_max_dimensions matches the supported ND rank");

    fb_fft_plan_t *plan = fb_fft_plan_c2c_nd(max_dims, sizes, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_fft_get_max_dimensions allows a max-rank ND plan");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS,
                  "fb_fft_get_max_dimensions max-rank ND plan executes");
    ASSERT_EQ_DBL(creal(out[0]), 8.0, 1e-9, "fb_fft_get_max_dimensions max-rank DC coefficient");
    ASSERT_EQ_DBL(cimag(out[0]), 0.0, 1e-9, "fb_fft_get_max_dimensions max-rank DC imaginary coefficient");
    for (int index = 1; index < 8; ++index) {
        double magnitude = cabs(out[index]);
        if (magnitude > max_non_dc) {
            max_non_dc = magnitude;
        }
    }
    ASSERT_TRUE(max_non_dc < 1e-9, "fb_fft_get_max_dimensions max-rank non-DC coefficients vanish");
    fb_fft_plan_destroy(plan);
}

int main(void) {
    TEST_SUITE("fb_fft_get_max_dimensions_basic");
    test_fb_fft_get_max_dimensions_returns_three();
    test_fb_fft_get_max_dimensions_is_stable();
    test_fb_fft_get_max_dimensions_matches_nd_plan_support();
    print_test_summary("fb_fft_get_max_dimensions_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}