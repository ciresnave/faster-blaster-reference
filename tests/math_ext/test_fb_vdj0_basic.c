#include <math.h>

#include "fb_math.h"
#include "test_common.h"

static void test_fb_vdj0_zero_length(void) {
    TEST_CASE("fb_vdj0 zero-length no-op");

    const double x[1] = {0.0};
    double y[1] = {11.0};

    fb_vdj0(0, x, y);

    ASSERT_EQ_DBL(y[0], 11.0, 0.0, "fb_vdj0 leaves output untouched for zero length");
}

static void test_fb_vdj0_numeric(void) {
    TEST_CASE("fb_vdj0 numeric values");

    const double x[3] = {0.0, 1.0, 2.0};
    const double expected[3] = {1.0, 0.7651976865579666, 0.22389077914123562};
    double y[3] = {0.0, 0.0, 0.0};

    fb_vdj0(3, x, y);

    for (int index = 0; index < 3; index++) {
        ASSERT_EQ_DBL(y[index], expected[index], 1e-6, "fb_vdj0 matches reference values");
    }
}

static void test_fb_vdj0_special_values(void) {
    TEST_CASE("fb_vdj0 special values");

    const double x[3] = {NAN, -0.0, 0.0};
    double y[3] = {0.0, 0.0, 0.0};

    fb_vdj0(3, x, y);

    ASSERT_TRUE(isnan(y[0]), "fb_vdj0 preserves NaN classification");
    ASSERT_EQ_DBL(y[1], 1.0, 1e-12, "fb_vdj0(-0) = 1");
    ASSERT_EQ_DBL(y[2], 1.0, 1e-12, "fb_vdj0(0) = 1");
}

static void test_fb_vdj0_even_symmetry(void) {
    TEST_CASE("fb_vdj0 even symmetry");

    const double x[2] = {-1.0, 1.0};
    double y[2] = {0.0, 0.0};

    fb_vdj0(2, x, y);

    ASSERT_EQ_DBL(y[0], y[1], 1e-12, "fb_vdj0 is even");
}

int main(void) {
    TEST_SUITE("fb_vdj0_basic");
    test_fb_vdj0_zero_length();
    test_fb_vdj0_numeric();
    test_fb_vdj0_special_values();
    test_fb_vdj0_even_symmetry();
    print_test_summary("fb_vdj0_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}