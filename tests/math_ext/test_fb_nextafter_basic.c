#include "blas_ieee754.h"
#include "test_common.h"

static void test_fb_nextafter_steps_toward_the_requested_direction(void) {
    const double denormal = get_smallest_denormal_d();

    TEST_SUITE("fb_nextafter basic");
    TEST_CASE("fb_nextafter steps toward the requested direction");

    ASSERT_TRUE(fb_nextafter(1.0, 1) > 1.0, "fb_nextafter steps upward from 1.0");
    ASSERT_TRUE(fb_nextafter(1.0, -1) < 1.0, "fb_nextafter steps downward from 1.0");
    ASSERT_TRUE(fb_nextafter(0.0, 1) == denormal, "fb_nextafter from zero returns DBL_TRUE_MIN");
}

int main(void) {
    reset_test_stats();
    test_fb_nextafter_steps_toward_the_requested_direction();
    print_test_summary("fb_nextafter basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}