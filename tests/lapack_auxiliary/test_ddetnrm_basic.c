/* Test for ddetnrm_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void ddetnrm_(double *det, double *base, int *exp);

static void test_ddetnrm_basic(void) {
    TEST_SUITE("ddetnrm_ basic");

    TEST_CASE("normalizes positive and negative determinants to mantissa and exponent");
    {
        double det = 12.0;
        double base = 0.0;
        int exp = 0;

        ddetnrm_(&det, &base, &exp);
        ASSERT_EQ_DBL(base, 1.5, 1.0e-12, "positive base");
        ASSERT_EQ_INT(exp, 3, "positive exponent");

        det = -0.75;
        ddetnrm_(&det, &base, &exp);
        ASSERT_EQ_DBL(base, -1.5, 1.0e-12, "negative base");
        ASSERT_EQ_INT(exp, -1, "negative exponent");
    }

    TEST_CASE("zero determinant returns neutral normalization");
    {
        double det = 0.0;
        double base = 9.0;
        int exp = 7;

        ddetnrm_(&det, &base, &exp);
        ASSERT_EQ_DBL(base, 1.0, 0.0, "zero base");
        ASSERT_EQ_INT(exp, 0, "zero exponent");
    }
}

int main(void) {
    srand(42);
    test_ddetnrm_basic();
    print_test_summary("ddetnrm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
