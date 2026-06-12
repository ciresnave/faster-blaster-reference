/* Test for dlay2_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dlay2_(double *a, double *b, double *c, double *rt1, double *rt2);

static void test_dlay2_basic(void) {
    TEST_SUITE("dlay2_ basic");
    TEST_CASE("computes exact roots for a non-trivial symmetric matrix");
    {
        double a = 2.0;
        double b = 1.0;
        double c = 2.0;
        double rt1 = 0.0;
        double rt2 = 0.0;

        dlay2_(&a, &b, &c, &rt1, &rt2);
        ASSERT_EQ_DBL(rt1, 3.0, 1e-12, "non-trivial rt1");
        ASSERT_EQ_DBL(rt2, 1.0, 1e-12, "non-trivial rt2");
    }

    TEST_CASE("zero off-diagonal returns a repeated diagonal root");
    {
        double a = 2.5;
        double b = 0.0;
        double c = 2.5;
        double rt1 = 0.0;
        double rt2 = 0.0;

        dlay2_(&a, &b, &c, &rt1, &rt2);
        ASSERT_EQ_DBL(rt1, 2.5, 1e-12, "repeated root rt1");
        ASSERT_EQ_DBL(rt2, 2.5, 1e-12, "repeated root rt2");
    }
}

int main(void) {
    srand(42);
    test_dlay2_basic();
    print_test_summary("dlay2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
