/* Test for zlaic1_ */
#include "../test_common.h"
#include <stdio.h>

extern void zlaic1_(int *job, int *j, double _Complex *x, double *sest, double _Complex *w, double _Complex *gamma,
                    double *sestpr, double _Complex *s, double _Complex *c__);

static void test_zlaic1_basic(void) {
    TEST_SUITE("zlaic1_ basic");
    TEST_CASE("Largest singular value special case");
    {
        int job = 1;
        int j = 1;
        double _Complex x[1] = {1.0 + 0.0 * _Complex_I};
        double sest = 0.0;
        double _Complex w[1] = {3.0 + 0.0 * _Complex_I};
        double _Complex gamma = 4.0 + 0.0 * _Complex_I;
        double sestpr = -1.0;
        double _Complex s = 0.0 + 0.0 * _Complex_I;
        double _Complex c = 0.0 + 0.0 * _Complex_I;

        zlaic1_(&job, &j, x, &sest, w, &gamma, &sestpr, &s, &c);

        ASSERT_EQ_DBL(sestpr, 5.0, 1.0e-12, "largest sestpr");
        ASSERT_EQ_DBL(__real__ s, 0.6, 1.0e-12, "largest s real");
        ASSERT_EQ_DBL(__imag__ s, 0.0, 1.0e-12, "largest s imag");
        ASSERT_EQ_DBL(__real__ c, 0.8, 1.0e-12, "largest c real");
        ASSERT_EQ_DBL(__imag__ c, 0.0, 1.0e-12, "largest c imag");
    }

    TEST_CASE("Smallest singular value special case preserves complex phases");
    {
        int job = 2;
        int j = 1;
        double _Complex x[1] = {1.0 + 0.0 * _Complex_I};
        double sest = 0.0;
        double _Complex w[1] = {2.0 + 1.0 * _Complex_I};
        double _Complex gamma = 3.0 - 4.0 * _Complex_I;
        double sestpr = -1.0;
        double _Complex s = 0.0 + 0.0 * _Complex_I;
        double _Complex c = 0.0 + 0.0 * _Complex_I;

        zlaic1_(&job, &j, x, &sest, w, &gamma, &sestpr, &s, &c);

        ASSERT_EQ_DBL(sestpr, 0.0, 1.0e-12, "smallest sestpr");
        ASSERT_EQ_DBL(__real__ s, -0.5477225575051661, 1.0e-12, "smallest s real");
        ASSERT_EQ_DBL(__imag__ s, -0.7302967433402214, 1.0e-12, "smallest s imag");
        ASSERT_EQ_DBL(__real__ c, 0.3651483716701107, 1.0e-12, "smallest c real");
        ASSERT_EQ_DBL(__imag__ c, -0.1825741858350554, 1.0e-12, "smallest c imag");
    }
}

int main(void) {
    srand(42);
    test_zlaic1_basic();
    print_test_summary("zlaic1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
