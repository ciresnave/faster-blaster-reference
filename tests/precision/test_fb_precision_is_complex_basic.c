#include "precision_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_precision_is_complex_basic");

    TEST_CASE("fb_precision_is_complex real precisions");
    ASSERT_EQ_INT(fb_precision_is_complex(FB_PRECISION_FLOAT), 0, "float is not complex");
    ASSERT_EQ_INT(fb_precision_is_complex(FB_PRECISION_DOUBLE), 0, "double is not complex");
    ASSERT_EQ_INT(fb_precision_is_complex(FB_PRECISION_ARBITRARY), 0, "arbitrary precision is not complex");

    TEST_CASE("fb_precision_is_complex complex precisions");
    ASSERT_EQ_INT(fb_precision_is_complex(FB_PRECISION_COMPLEX_FLOAT), 1, "complex float is complex");
    ASSERT_EQ_INT(fb_precision_is_complex(FB_PRECISION_COMPLEX_DOUBLE), 1, "complex double is complex");

    TEST_CASE("fb_precision_is_complex invalid precision");
    int is_complex = fb_precision_is_complex((fb_precision_t)77);
    if (is_complex != 0) {
        fail_message("invalid precision should not be classified as complex");
    }
    ASSERT_EQ_INT(is_complex, 0, "invalid precision reports not complex");

    print_test_summary("fb_precision_is_complex_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
