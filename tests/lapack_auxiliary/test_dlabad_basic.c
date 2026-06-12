/* Tests for dlabad_ */
#include "../test_common.h"
#include <float.h>
#include <math.h>

extern void dlabad_(double *small, double *large);

static void test_dlabad_no_adjustment(void) {
    TEST_SUITE("dlabad_ unchanged path");
    TEST_CASE("Leaves normal IEEE bounds unchanged");
    {
        double small = DBL_MIN;
        double large = DBL_MAX;

        dlabad_(&small, &large);

        ASSERT_EQ_DBL(small, DBL_MIN, 0.0, "small unchanged");
        ASSERT_EQ_DBL(large, DBL_MAX, 0.0, "large unchanged");
    }
}

static void test_dlabad_does_not_clamp_small_when_exponent_range_is_ordinary(void) {
    TEST_SUITE("dlabad_ no implicit clamping");
    TEST_CASE("Leaves tiny finite values alone when exponent range test does not trigger");
    {
        double small = 1.0e-320;
        double large = 1.0;

        dlabad_(&small, &large);

        ASSERT_EQ_DBL(small, 1.0e-320, 0.0, "small preserved");
        ASSERT_EQ_DBL(large, 1.0, 0.0, "large preserved");
    }
}

static void test_dlabad_adjustment(void) {
    TEST_SUITE("dlabad_ adjusted path");
    TEST_CASE("Applies square-root scaling when large has huge exponent range");
    {
        double small = 1.0e-300;
        double large = __builtin_inf();

        dlabad_(&small, &large);

        ASSERT_EQ_DBL(small, 1.0e-150, 1.0e-12, "small square-rooted");
        ASSERT_TRUE(large > DBL_MAX * 0.5, "large remains huge after square root");
    }
}

static void test_dlabad_preserves_nan_large(void) {
    TEST_SUITE("dlabad_ NaN handling");
    TEST_CASE("Leaves NaN large unchanged because the exponent-range comparison is false");
    {
        double small = 2.0e-200;
        double large = NAN;

        dlabad_(&small, &large);

        ASSERT_EQ_DBL(small, 2.0e-200, 0.0, "small preserved when large is NaN");
        ASSERT_TRUE(isnan(large), "large remains NaN");
    }
}

static void test_dlabad_preserves_negative_zero_when_adjusting(void) {
    TEST_SUITE("dlabad_ signed zero");
    TEST_CASE("Preserves the sign of zero when the square-root adjustment path triggers");
    {
        double small = -0.0;
        double large = __builtin_inf();

        dlabad_(&small, &large);

        ASSERT_EQ_DBL(small, 0.0, 0.0, "square root keeps zero magnitude");
        ASSERT_TRUE(signbit(small), "square root preserves negative zero");
        ASSERT_TRUE(large > DBL_MAX * 0.5, "large remains huge after square root of infinity");
    }
}

int main(void) {
    srand(42);
    test_dlabad_no_adjustment();
    test_dlabad_does_not_clamp_small_when_exponent_range_is_ordinary();
    test_dlabad_adjustment();
    test_dlabad_preserves_nan_large();
    test_dlabad_preserves_negative_zero_when_adjusting();
    print_test_summary("dlabad_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
