/* Deterministic tests for dgivnm_. */
#include "../test_common.h"

extern void dgivnm_(double *a, double *b, double *c, double *s, double *r);

static void test_dgivnm_basic(void) {
    TEST_SUITE("dgivnm_ basic");

    TEST_CASE("Returns identity rotation when b is zero");
    {
        double a = 3.0;
        double b = 0.0;
        double c = 0.0;
        double s = 0.0;
        double r = 0.0;

        dgivnm_(&a, &b, &c, &s, &r);

        ASSERT_EQ_DBL(c, 1.0, 1.0E-12, "dgivnm b=0 cosine");
        ASSERT_EQ_DBL(s, 0.0, 1.0E-12, "dgivnm b=0 sine");
        ASSERT_EQ_DBL(r, 3.0, 1.0E-12, "dgivnm b=0 radius");
    }

    TEST_CASE("Returns unit sine when a is zero");
    {
        double a = 0.0;
        double b = -4.0;
        double c = 0.0;
        double s = 0.0;
        double r = 0.0;

        dgivnm_(&a, &b, &c, &s, &r);

        ASSERT_EQ_DBL(c, 0.0, 1.0E-12, "dgivnm a=0 cosine");
        ASSERT_EQ_DBL(s, 1.0, 1.0E-12, "dgivnm a=0 sine");
        ASSERT_EQ_DBL(r, -4.0, 1.0E-12, "dgivnm a=0 radius");
    }

    TEST_CASE("Matches the 3-4-5 rotation");
    {
        double a = 3.0;
        double b = 4.0;
        double c = 0.0;
        double s = 0.0;
        double r = 0.0;
        double unit_norm;

        dgivnm_(&a, &b, &c, &s, &r);

        unit_norm = (c * c) + (s * s);
        ASSERT_EQ_DBL(c, 0.6, 1.0E-12, "dgivnm cosine");
        ASSERT_EQ_DBL(s, 0.8, 1.0E-12, "dgivnm sine");
        ASSERT_EQ_DBL(r, 5.0, 1.0E-12, "dgivnm radius");
        ASSERT_EQ_DBL(unit_norm, 1.0, 1.0E-12, "dgivnm unit norm");
    }

    TEST_CASE("Remains finite for large scaled inputs");
    {
        double a = 3.0E200;
        double b = 4.0E200;
        double c = 0.0;
        double s = 0.0;
        double r = 0.0;
        double unit_norm;

        dgivnm_(&a, &b, &c, &s, &r);

        unit_norm = (c * c) + (s * s);
        ASSERT_TRUE(isfinite(c), "dgivnm scaled cosine finite");
        ASSERT_TRUE(isfinite(s), "dgivnm scaled sine finite");
        ASSERT_TRUE(isfinite(r), "dgivnm scaled radius finite");
        ASSERT_EQ_DBL(unit_norm, 1.0, 1.0E-12, "dgivnm scaled unit norm");
        ASSERT_EQ_DBL(r, 5.0E200, 1.0E186, "dgivnm scaled radius");
    }
}

int main(void) {
    srand(42);
    test_dgivnm_basic();
    print_test_summary("dgivnm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
