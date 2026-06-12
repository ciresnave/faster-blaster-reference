#include "precision_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_precision_size_basic");

    TEST_CASE("fb_precision_size ieee sizes");
    ASSERT_EQ_INT((int)fb_precision_size(FB_PRECISION_FLOAT), (int)sizeof(float), "float size");
    ASSERT_EQ_INT((int)fb_precision_size(FB_PRECISION_DOUBLE), (int)sizeof(double), "double size");

    TEST_CASE("fb_precision_size complex and arbitrary sizes");
    ASSERT_EQ_INT((int)fb_precision_size(FB_PRECISION_COMPLEX_FLOAT), (int)(sizeof(float) * 2), "complex float size");
    ASSERT_EQ_INT((int)fb_precision_size(FB_PRECISION_COMPLEX_DOUBLE), (int)(sizeof(double) * 2), "complex double size");
    ASSERT_EQ_INT((int)fb_precision_size(FB_PRECISION_ARBITRARY), 0, "arbitrary precision reports variable size");

    TEST_CASE("fb_precision_size invalid precision");
    fb_precision_t invalid = (fb_precision_t)99;
    size_t invalid_size = fb_precision_size(invalid);
    if (invalid_size != 0) {
        fail_message("invalid precision should return zero size");
    }
    ASSERT_EQ_INT((int)invalid_size, 0, "invalid precision size is zero");

    print_test_summary("fb_precision_size_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
