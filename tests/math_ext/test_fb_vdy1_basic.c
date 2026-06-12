#include <math.h>

#include "fb_math.h"
#include "test_common.h"

static void test_fb_vdy1_zero_length(void) {
    TEST_CASE("fb_vdy1 zero-length no-op");

    const double x[1] = {1.0};
    double y[1] = {19.0};

    fb_vdy1(0, x, y);

    ASSERT_EQ_DBL(y[0], 19.0, 0.0, "fb_vdy1 leaves output untouched for zero length");
}

static void test_fb_vdy1_numeric(void) {
    TEST_CASE("fb_vdy1 numeric values");

    const double x[3] = {1.0, 2.0, 4.0};
    const double expected[3] = {-0.7812128213002887, -0.10703243154093755, 0.3979257105571000};
    double y[3] = {0.0, 0.0, 0.0};

    fb_vdy1(3, x, y);

    for (int index = 0; index < 3; index++) {
        ASSERT_EQ_DBL(y[index], expected[index], 1e-6, "fb_vdy1 matches reference values");
    }
}

static void test_fb_vdy1_special_values(void) {
    TEST_CASE("fb_vdy1 special values");

    const double x[3] = {NAN, 0.0, 0.0};
    double y[3] = {0.0, 0.0, 0.0};

    fb_vdy1(3, x, y);

    ASSERT_TRUE(isnan(y[0]), "fb_vdy1 preserves NaN classification");
    ASSERT_TRUE(isinf(y[1]), "fb_vdy1(0) is singular");
    ASSERT_TRUE(signbit(y[1]), "fb_vdy1(0) is negative infinity");
    ASSERT_TRUE(isinf(y[2]), "fb_vdy1 duplicate singular case remains infinite");
    ASSERT_TRUE(signbit(y[2]), "fb_vdy1 duplicate singular case remains negative");
}

int main(void) {
    TEST_SUITE("fb_vdy1_basic");
    test_fb_vdy1_zero_length();
    test_fb_vdy1_numeric();
    test_fb_vdy1_special_values();
    print_test_summary("fb_vdy1_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}