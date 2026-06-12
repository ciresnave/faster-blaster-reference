#include <math.h>

#include "fb_math.h"
#include "test_common.h"

static void test_fb_vdj1_zero_length(void) {
    TEST_CASE("fb_vdj1 zero-length no-op");

    const double x[1] = {0.0};
    double y[1] = {13.0};

    fb_vdj1(0, x, y);

    ASSERT_EQ_DBL(y[0], 13.0, 0.0, "fb_vdj1 leaves output untouched for zero length");
}

static void test_fb_vdj1_numeric(void) {
    TEST_CASE("fb_vdj1 numeric values");

    const double x[3] = {0.0, 1.0, 2.0};
    const double expected[3] = {0.0, 0.4400505857449335, 0.5767248077568734};
    double y[3] = {0.0, 0.0, 0.0};

    fb_vdj1(3, x, y);

    for (int index = 0; index < 3; index++) {
        ASSERT_EQ_DBL(y[index], expected[index], 1e-6, "fb_vdj1 matches reference values");
    }
}

static void test_fb_vdj1_special_values(void) {
    TEST_CASE("fb_vdj1 special values");

    const double x[3] = {NAN, -0.0, 0.0};
    double y[3] = {0.0, 0.0, 0.0};

    fb_vdj1(3, x, y);

    ASSERT_TRUE(isnan(y[0]), "fb_vdj1 preserves NaN classification");
    ASSERT_EQ_DBL(y[1], 0.0, 0.0, "fb_vdj1(-0) = -0");
    ASSERT_TRUE(signbit(y[1]), "fb_vdj1 preserves negative zero sign");
    ASSERT_EQ_DBL(y[2], 0.0, 0.0, "fb_vdj1(0) = 0");
    ASSERT_TRUE(!signbit(y[2]), "fb_vdj1 keeps positive zero sign");
}

int main(void) {
    TEST_SUITE("fb_vdj1_basic");
    test_fb_vdj1_zero_length();
    test_fb_vdj1_numeric();
    test_fb_vdj1_special_values();
    print_test_summary("fb_vdj1_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}