#include <math.h>

#include "fb_math.h"
#include "test_common.h"

static void test_fb_vderfinv_zero_length(void) {
    TEST_CASE("fb_vderfinv zero-length no-op");

    const double x[1] = {0.0};
    double y[1] = {42.0};

    fb_vderfinv(0, x, y);

    ASSERT_EQ_DBL(y[0], 42.0, 0.0, "fb_vderfinv leaves output untouched for zero length");
}

static void test_fb_vderfinv_numeric(void) {
    TEST_CASE("fb_vderfinv numeric values");

    const double x[3] = {0.0, erf(1.0), erf(-0.5)};
    const double expected[3] = {0.0, 1.0, -0.5};
    double y[3] = {0.0, 0.0, 0.0};

    fb_vderfinv(3, x, y);

    for (int index = 0; index < 3; index++) {
        ASSERT_EQ_DBL(y[index], expected[index], 1e-6, "fb_vderfinv numeric inversion");
        ASSERT_EQ_DBL(erf(y[index]), x[index], 1e-6, "fb_vderfinv round-trips through erf");
    }
}

static void test_fb_vderfinv_special_values(void) {
    TEST_CASE("fb_vderfinv special values");

    const double x[3] = {NAN, -0.0, 0.0};
    double y[3] = {0.0, 0.0, 0.0};

    fb_vderfinv(3, x, y);

    ASSERT_TRUE(isnan(y[0]), "fb_vderfinv preserves NaN classification");
    ASSERT_EQ_DBL(y[1], 0.0, 0.0, "fb_vderfinv(-0) = -0");
    ASSERT_TRUE(signbit(y[1]), "fb_vderfinv preserves negative zero sign");
    ASSERT_EQ_DBL(y[2], 0.0, 0.0, "fb_vderfinv(0) = 0");
    ASSERT_TRUE(!signbit(y[2]), "fb_vderfinv keeps positive zero sign");
}

int main(void) {
    TEST_SUITE("fb_vderfinv_basic");
    test_fb_vderfinv_zero_length();
    test_fb_vderfinv_numeric();
    test_fb_vderfinv_special_values();
    print_test_summary("fb_vderfinv_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}