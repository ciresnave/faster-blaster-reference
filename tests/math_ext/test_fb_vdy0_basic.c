#include <math.h>

#include "fb_math.h"
#include "test_common.h"

static void test_fb_vdy0_zero_length(void) {
    TEST_CASE("fb_vdy0 zero-length no-op");

    const double x[1] = {1.0};
    double y[1] = {17.0};

    fb_vdy0(0, x, y);

    ASSERT_EQ_DBL(y[0], 17.0, 0.0, "fb_vdy0 leaves output untouched for zero length");
}

static void test_fb_vdy0_numeric(void) {
    TEST_CASE("fb_vdy0 numeric values");

    const double x[3] = {1.0, 2.0, 4.0};
    const double expected[3] = {0.08825696421567696, 0.5103756726497451, -0.01694073932506499};
    double y[3] = {0.0, 0.0, 0.0};

    fb_vdy0(3, x, y);

    for (int index = 0; index < 3; index++) {
        ASSERT_EQ_DBL(y[index], expected[index], 1e-6, "fb_vdy0 matches reference values");
    }
}

static void test_fb_vdy0_special_values(void) {
    TEST_CASE("fb_vdy0 special values");

    const double x[3] = {NAN, 0.0, -0.0};
    double y[3] = {0.0, 0.0, 0.0};

    fb_vdy0(3, x, y);

    ASSERT_TRUE(isnan(y[0]), "fb_vdy0 preserves NaN classification");
    ASSERT_TRUE(isinf(y[1]), "fb_vdy0(0) is singular");
    ASSERT_TRUE(signbit(y[1]), "fb_vdy0(0) is negative infinity");
    ASSERT_TRUE(isinf(y[2]), "fb_vdy0(-0) is singular");
    ASSERT_TRUE(signbit(y[2]), "fb_vdy0(-0) is negative infinity");
}

int main(void) {
    TEST_SUITE("fb_vdy0_basic");
    test_fb_vdy0_zero_length();
    test_fb_vdy0_numeric();
    test_fb_vdy0_special_values();
    print_test_summary("fb_vdy0_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}