#include "blas_ieee754.h"
#include "test_common.h"

static void test_fb_isfinite_accepts_only_finite_values(void) {
    TEST_SUITE("fb_isfinite basic");
    TEST_CASE("fb_isfinite accepts only finite values");

    ASSERT_TRUE(fb_isfinite(1.0) != 0, "fb_isfinite accepts finite value");
    ASSERT_TRUE(fb_isfinite(INFINITY) == 0, "fb_isfinite rejects infinity");
}

int main(void) {
    reset_test_stats();
    test_fb_isfinite_accepts_only_finite_values();
    print_test_summary("fb_isfinite basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}