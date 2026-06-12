/* Test for slaesy_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void slaesy_(float *a, float *b, float *c, float *rt1, float *rt2, float *evscal, float *cs1, float *sn1);

static void test_slaesy_basic(void) {
    TEST_SUITE("slaesy_ basic");

    TEST_CASE("diagonal matrix returns eigenvalues sorted by magnitude");
    {
        float a = 1.0F;
        float b = 0.0F;
        float c = 3.0F;
        float rt1 = 0.0F;
        float rt2 = 0.0F;
        float evscal = -7.0F;
        float cs1 = 0.0F;
        float sn1 = 0.0F;

        slaesy_(&a, &b, &c, &rt1, &rt2, &evscal, &cs1, &sn1);

        ASSERT_EQ_FLT(rt1, 3.0F, 1.0e-5F, "rt1");
        ASSERT_EQ_FLT(rt2, 1.0F, 1.0e-5F, "rt2");
        ASSERT_EQ_FLT(cs1, 0.0F, 1.0e-5F, "cs1");
        ASSERT_EQ_FLT(sn1, 1.0F, 1.0e-5F, "sn1");
        ASSERT_EQ_FLT(evscal, 1.0F, 1.0e-5F, "evscal");
    }

    TEST_CASE("off-diagonal symmetric matrix satisfies eigen identities");
    {
        float a = 1.0F;
        float b = 2.0F;
        float c = 3.0F;
        float rt1 = 0.0F;
        float rt2 = 0.0F;
        float evscal = 0.0F;
        float cs1 = 0.0F;
        float sn1 = 0.0F;
        float trace;
        float determinant;
        float residual0;
        float residual1;
        float norm;

        slaesy_(&a, &b, &c, &rt1, &rt2, &evscal, &cs1, &sn1);

        trace = rt1 + rt2;
        determinant = rt1 * rt2;
        residual0 = (a * cs1) + (b * sn1) - (rt1 * cs1);
        residual1 = (b * cs1) + (c * sn1) - (rt1 * sn1);
        norm = (cs1 * cs1) + (sn1 * sn1);

        ASSERT_TRUE(fabsf(rt1) >= fabsf(rt2), "rt1 has greater magnitude");
        ASSERT_EQ_FLT(trace, 4.0F, 1.0e-4F, "trace");
        ASSERT_EQ_FLT(determinant, -1.0F, 1.0e-4F, "determinant");
        ASSERT_EQ_FLT(residual0, 0.0F, 1.0e-4F, "eigenvector residual row 0");
        ASSERT_EQ_FLT(residual1, 0.0F, 1.0e-4F, "eigenvector residual row 1");
        ASSERT_EQ_FLT(norm, 1.0F, 1.0e-4F, "normalized eigenvector");
        ASSERT_EQ_FLT(evscal, cs1, 1.0e-5F, "evscal matches cs1");
    }
}

int main(void) {
    srand(42);
    test_slaesy_basic();
    print_test_summary("slaesy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
