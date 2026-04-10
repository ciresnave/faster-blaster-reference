/* Test for slas2_ */
#include "../test_common.h"
#include <math.h>

extern void slas2_(float *a, float *b, float *c, float *rt1, float *rt2);

static void expected_singular_values_f(float a, float b, float c, float *ssmin, float *ssmax) {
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

    *ssmin = (float)sqrtl(eigmin);
    *ssmax = (float)sqrtl(eigmax);
}

static void run_case_f(float a, float b, float c, float expected_min, float expected_max, const char *label) {
    float rt1 = -1.0F;
    float rt2 = -1.0F;

    slas2_(&a, &b, &c, &rt1, &rt2);

    ASSERT_EQ_FLT(rt1, expected_min, 1.0e-5F, label);
    ASSERT_EQ_FLT(rt2, expected_max, 1.0e-5F, label);
    ASSERT_TRUE(rt1 <= rt2, "slas2_ orders singular values");
}

static void test_slas2_basic(void) {
    TEST_SUITE("slas2_ basic");

    TEST_CASE("Diagonal matrix");
    {
        run_case_f(3.0F, 0.0F, 4.0F, 3.0F, 4.0F, "slas2_ diagonal values");
    }

    TEST_CASE("Rank-1 matrix");
    {
        run_case_f(3.0F, 4.0F, 0.0F, 0.0F, 5.0F, "slas2_ rank-1 values");
    }

    TEST_CASE("General coupled matrix");
    {
        float expected_min;
        float expected_max;

        expected_singular_values_f(1.0F, 2.0F, 3.0F, &expected_min, &expected_max);
        run_case_f(1.0F, 2.0F, 3.0F, expected_min, expected_max, "slas2_ general values");
    }

    TEST_CASE("Large scaling stays finite");
    {
        float expected_min;
        float expected_max;
        float a = 3.0e20F;
        float b = 4.0e20F;
        float c = 0.0F;
        float rt1 = -1.0F;
        float rt2 = -1.0F;

        expected_singular_values_f(a, b, c, &expected_min, &expected_max);
        slas2_(&a, &b, &c, &rt1, &rt2);

        ASSERT_TRUE(isfinite(rt1) && isfinite(rt2), "slas2_ large scaling finite");
        ASSERT_EQ_FLT(rt1, expected_min, 1.0e-4F, "slas2_ large scaling min");
        ASSERT_EQ_FLT(rt2, expected_max, 1.0e-4F, "slas2_ large scaling max");
    }

    TEST_CASE("Sign invariance");
    {
        float pos_min = -1.0F;
        float pos_max = -1.0F;
        float neg_min = -1.0F;
        float neg_max = -1.0F;
        float a1 = 1.5F;
        float b1 = 2.5F;
        float c1 = -3.5F;
        float a2 = -1.5F;
        float b2 = -2.5F;
        float c2 = 3.5F;

        slas2_(&a1, &b1, &c1, &pos_min, &pos_max);
        slas2_(&a2, &b2, &c2, &neg_min, &neg_max);

        ASSERT_EQ_FLT(neg_min, pos_min, 1.0e-5F, "slas2_ sign-invariant min");
        ASSERT_EQ_FLT(neg_max, pos_max, 1.0e-5F, "slas2_ sign-invariant max");
    }
}

int main(void) {
    srand(42);
    test_slas2_basic();
    print_test_summary("slas2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
