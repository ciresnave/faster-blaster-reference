/* Tests for slaev2_ */
#include "../test_common.h"

extern void slaev2_(float *a, float *b, float *c, float *rt1, float *rt2, float *cs1, float *sn1);

static float offdiag_residual_f(float a, float b, float c, float cs, float sn) {
    return (b * ((cs * cs) - (sn * sn))) - (cs * sn * (a - c));
}

static void test_slaev2_diagonal_case(void) {
    TEST_SUITE("slaev2_ diagonal case");
    TEST_CASE("Returns sorted eigenvalues and identity rotation for diagonal input");
    {
        float a = 5.0F;
        float b = 0.0F;
        float c = 2.0F;
        float rt1 = 0.0F;
        float rt2 = 0.0F;
        float cs1 = 0.0F;
        float sn1 = 0.0F;

        slaev2_(&a, &b, &c, &rt1, &rt2, &cs1, &sn1);

        ASSERT_EQ_FLT(rt1, 5.0F, 1.0e-6F, "largest eigenvalue");
        ASSERT_EQ_FLT(rt2, 2.0F, 1.0e-6F, "smallest eigenvalue");
        ASSERT_EQ_FLT(cs1, 1.0F, 1.0e-6F, "cs1");
        ASSERT_EQ_FLT(sn1, 0.0F, 1.0e-6F, "sn1");
    }
}

static void test_slaev2_coupled_case(void) {
    TEST_SUITE("slaev2_ coupled case");
    TEST_CASE("Produces normalized rotation and correct eigenvalues for [[1,2],[2,3]]");
    {
        float a = 1.0F;
        float b = 2.0F;
        float c = 3.0F;
        float rt1 = 0.0F;
        float rt2 = 0.0F;
        float cs1 = 0.0F;
        float sn1 = 0.0F;
        float norm_sq;
        float residual;

        slaev2_(&a, &b, &c, &rt1, &rt2, &cs1, &sn1);

        norm_sq = (cs1 * cs1) + (sn1 * sn1);
        residual = offdiag_residual_f(a, b, c, cs1, sn1);

        ASSERT_EQ_FLT(rt1, 4.2360678F, 1.0e-5F, "largest eigenvalue");
        ASSERT_EQ_FLT(rt2, -0.23606798F, 1.0e-5F, "smallest eigenvalue");
        ASSERT_EQ_FLT(norm_sq, 1.0F, 1.0e-5F, "rotation normalized");
        ASSERT_EQ_FLT(residual, 0.0F, 1.0e-5F, "off-diagonal eliminated");
    }
}

static void test_slaev2_large_scaling_case(void) {
    TEST_SUITE("slaev2_ scaling");
    TEST_CASE("Handles large equal entries without overflow");
    {
        float a = 1.0e20F;
        float b = 1.0e20F;
        float c = 1.0e20F;
        float rt1 = 0.0F;
        float rt2 = 0.0F;
        float cs1 = 0.0F;
        float sn1 = 0.0F;
        float residual;

        slaev2_(&a, &b, &c, &rt1, &rt2, &cs1, &sn1);
        residual = offdiag_residual_f(a, b, c, cs1, sn1);

        ASSERT_EQ_FLT(rt1, 2.0e20F, 1.0e-5F, "largest eigenvalue");
        ASSERT_EQ_FLT(rt2, 0.0F, 1.0e-5F, "smallest eigenvalue");
        ASSERT_EQ_FLT(residual, 0.0F, 1.0e-4F, "off-diagonal eliminated");
    }
}

int main(void) {
    srand(42);
    test_slaev2_diagonal_case();
    test_slaev2_coupled_case();
    test_slaev2_large_scaling_case();
    print_test_summary("slaev2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
