#include "precision_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_precision_base_basic");

    TEST_CASE("fb_precision_base complex precisions");
    ASSERT_EQ_INT((int)fb_precision_base(FB_PRECISION_COMPLEX_FLOAT), (int)FB_PRECISION_FLOAT,
                  "complex float base precision");
    ASSERT_EQ_INT((int)fb_precision_base(FB_PRECISION_COMPLEX_DOUBLE), (int)FB_PRECISION_DOUBLE,
                  "complex double base precision");

    TEST_CASE("fb_precision_base passthrough precisions");
    ASSERT_EQ_INT((int)fb_precision_base(FB_PRECISION_FLOAT), (int)FB_PRECISION_FLOAT, "float is unchanged");
    ASSERT_EQ_INT((int)fb_precision_base(FB_PRECISION_DOUBLE), (int)FB_PRECISION_DOUBLE, "double is unchanged");
    ASSERT_EQ_INT((int)fb_precision_base(FB_PRECISION_ARBITRARY), (int)FB_PRECISION_ARBITRARY,
                  "arbitrary precision is unchanged");

    TEST_CASE("fb_precision_base invalid precision");
    fb_precision_t invalid = (fb_precision_t)-3;
    fb_precision_t invalid_base = fb_precision_base(invalid);
    if (invalid_base != invalid) {
        fail_message("invalid precision should round-trip through base query");
    }
    ASSERT_EQ_INT((int)invalid_base, (int)invalid, "invalid precision is preserved");

    print_test_summary("fb_precision_base_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
