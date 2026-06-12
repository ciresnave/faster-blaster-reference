#include "blas_ieee754.h"
#include "test_common.h"

static void test_fb_isnormal_accepts_only_normal_values(void) {
    const double denormal = get_smallest_denormal_d();

    TEST_SUITE("fb_isnormal basic");
    TEST_CASE("fb_isnormal accepts only normal values");

    ASSERT_TRUE(fb_isnormal(1.0) != 0, "fb_isnormal detects normal value");
    ASSERT_TRUE(fb_isnormal(denormal) == 0, "fb_isnormal rejects denormal value");
}

int main(void) {
    reset_test_stats();
    test_fb_isnormal_accepts_only_normal_values();
    print_test_summary("fb_isnormal basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}