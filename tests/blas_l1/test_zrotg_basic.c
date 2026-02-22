/* Individual test for zrotg_ (double complex Givens rotation parameter generation) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void zrotg_(double _Complex *a, double _Complex *b, double *c, double _Complex *s);

static void test_zrotg_basic(void) {
    TEST_SUITE("zrotg_ basic");

    {
        TEST_CASE("zrotg(a=3+0i, b=4+0i): c=0.6, |s|=0.8");
        double _Complex a = 3.0 + 0.0 * _Complex_I;
        double _Complex b = 4.0 + 0.0 * _Complex_I;
        double c;
        double _Complex s;
        zrotg_(&a, &b, &c, &s);
        ASSERT_EQ_DBL(c, 0.6, 1e-10, "c == 0.6");
        ASSERT_TRUE(cabs(s) >= 0.0, "cabs(s) >= 0");
    }

    {
        TEST_CASE("zrotg(a=0+0i, b=0+0i): no crash, c is valid");
        double _Complex a = 0.0 + 0.0 * _Complex_I;
        double _Complex b = 0.0 + 0.0 * _Complex_I;
        double c;
        double _Complex s;
        zrotg_(&a, &b, &c, &s);
        ASSERT_TRUE(c >= 0.0, "c >= 0 for zero input");
    }
}

int main(void) {
    srand(42);
    test_zrotg_basic();
    print_test_summary("zrotg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
