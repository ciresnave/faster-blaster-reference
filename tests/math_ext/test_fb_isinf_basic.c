#include "blas_ieee754.h"
#include "test_common.h"

static void test_fb_isinf_detects_infinite_values(void) {
    TEST_SUITE("fb_isinf basic");
    TEST_CASE("fb_isinf detects infinite values");

    ASSERT_TRUE(fb_isinf(INFINITY) != 0, "fb_isinf detects infinity");
    ASSERT_TRUE(fb_isinf(1.0) == 0, "fb_isinf rejects finite value");
}

int main(void) {
    reset_test_stats();
    test_fb_isinf_detects_infinite_values();
    print_test_summary("fb_isinf basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}