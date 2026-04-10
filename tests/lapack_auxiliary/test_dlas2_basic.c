/* Test for dlas2_ */
#include "../test_common.h"
#include <math.h>

extern void dlas2_(double *a, double *b, double *c, double *rt1, double *rt2);

static void expected_singular_values_d(double a, double b, double c, double *ssmin, double *ssmax) {
    long double fa = fabsl((long double)a);
    long double ga = fabsl((long double)b);
    long double ha = fabsl((long double)c);
    long double trace = (fa * fa) + (ga * ga) + (ha * ha);
    long double det = (fa * ha) * (fa * ha);
    long double disc = (trace * trace) - (4.0L * det);
    long double root;
    long double eigmin;
    long double eigmax;

    if (disc < 0.0L && disc > -1.0e-18L * trace * trace) {
        disc = 0.0L;
    }

    root = sqrtl(disc);
    eigmax = 0.5L * (trace + root);
    eigmin = 0.5L * (trace - root);

    if (eigmin < 0.0L) {
        eigmin = 0.0L;
    }

    *ssmin = (double)sqrtl(eigmin);
    *ssmax = (double)sqrtl(eigmax);
}

static void run_case_d(double a, double b, double c, double expected_min, double expected_max, const char *label) {
    double rt1 = -1.0;
    double rt2 = -1.0;

    dlas2_(&a, &b, &c, &rt1, &rt2);

    ASSERT_EQ_DBL(rt1, expected_min, 1.0e-12, label);
    ASSERT_EQ_DBL(rt2, expected_max, 1.0e-12, label);
    ASSERT_TRUE(rt1 <= rt2, "dlas2_ orders singular values");
}

static void test_dlas2_basic(void) {
    TEST_SUITE("dlas2_ basic");

    TEST_CASE("Diagonal matrix");
    {
        run_case_d(5.0, 0.0, 12.0, 5.0, 12.0, "dlas2_ diagonal values");
    }

    TEST_CASE("Rank-1 matrix");
    {
        run_case_d(3.0, 4.0, 0.0, 0.0, 5.0, "dlas2_ rank-1 values");
    }

    TEST_CASE("General coupled matrix");
    {
        double expected_min;
        double expected_max;

        expected_singular_values_d(1.0, 2.0, 3.0, &expected_min, &expected_max);
        run_case_d(1.0, 2.0, 3.0, expected_min, expected_max, "dlas2_ general values");
    }

    TEST_CASE("Large scaling stays finite");
    {
        double expected_min;
        double expected_max;
        double a = 3.0e200;
        double b = 4.0e200;
        double c = 0.0;
        double rt1 = -1.0;
        double rt2 = -1.0;

        expected_singular_values_d(a, b, c, &expected_min, &expected_max);
        dlas2_(&a, &b, &c, &rt1, &rt2);

        ASSERT_TRUE(isfinite(rt1) && isfinite(rt2), "dlas2_ large scaling finite");
        ASSERT_EQ_DBL(rt1, expected_min, 1.0e-12, "dlas2_ large scaling min");
        ASSERT_EQ_DBL(rt2, expected_max, 1.0e-12, "dlas2_ large scaling max");
    }

    TEST_CASE("Sign invariance");
    {
        double pos_min = -1.0;
        double pos_max = -1.0;
        double neg_min = -1.0;
        double neg_max = -1.0;
        double a1 = 1.5;
        double b1 = 2.5;
        double c1 = -3.5;
        double a2 = -1.5;
        double b2 = -2.5;
        double c2 = 3.5;

        dlas2_(&a1, &b1, &c1, &pos_min, &pos_max);
        dlas2_(&a2, &b2, &c2, &neg_min, &neg_max);

        ASSERT_EQ_DBL(neg_min, pos_min, 1.0e-12, "dlas2_ sign-invariant min");
        ASSERT_EQ_DBL(neg_max, pos_max, 1.0e-12, "dlas2_ sign-invariant max");
    }
}

int main(void) {
    srand(42);
    test_dlas2_basic();
    print_test_summary("dlas2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
