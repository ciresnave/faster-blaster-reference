/* Tests for slarfg_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slarfg_(int *n, float *alpha, float *x, int *incx, float *tau);

static void test_slarfg_basic(void) {
    TEST_SUITE("slarfg_ basic");

    TEST_CASE("Trivial n=1 leaves alpha unchanged");
    {
        int n = 1;
        int incx = 1;
        float alpha = 2.5F;
        float x[1] = {7.0F};
        float tau = -1.0F;

        slarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(alpha, 2.5F, 1.0e-6F, "slarfg trivial alpha");
        ASSERT_EQ_FLT(x[0], 7.0F, 1.0e-6F, "slarfg trivial x");
        ASSERT_EQ_FLT(tau, 0.0F, 1.0e-6F, "slarfg trivial tau");
    }

    TEST_CASE("Zero tail returns tau zero");
    {
        int n = 3;
        int incx = 1;
        float alpha = -4.0F;
        float x[2] = {0.0F, 0.0F};
        float tau = 3.0F;

        slarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(alpha, -4.0F, 1.0e-6F, "slarfg zero tail alpha");
        ASSERT_EQ_FLT(x[0], 0.0F, 1.0e-6F, "slarfg zero tail x0");
        ASSERT_EQ_FLT(x[1], 0.0F, 1.0e-6F, "slarfg zero tail x1");
        ASSERT_EQ_FLT(tau, 0.0F, 1.0e-6F, "slarfg zero tail tau");
    }

    TEST_CASE("Basic two-element reflector matches reference values");
    {
        int n = 2;
        int incx = 1;
        float alpha = 1.0F;
        float x[1] = {1.0F};
        float tau = 0.0F;

        slarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(alpha, -1.41421356F, 1.0e-5F, "slarfg basic alpha");
        ASSERT_EQ_FLT(x[0], 0.41421356F, 1.0e-5F, "slarfg basic x");
        ASSERT_EQ_FLT(tau, 1.70710678F, 1.0e-5F, "slarfg basic tau");
    }

    TEST_CASE("Strided input updates only used elements");
    {
        int n = 3;
        int incx = 2;
        float alpha = 2.0F;
        float x[4] = {1.0F, 99.0F, 2.0F, 88.0F};
        float tau = 0.0F;

        slarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(alpha, -3.0F, 1.0e-6F, "slarfg stride alpha");
        ASSERT_EQ_FLT(x[0], 0.2F, 1.0e-6F, "slarfg stride x0");
        ASSERT_EQ_FLT(x[2], 0.4F, 1.0e-6F, "slarfg stride x2");
        ASSERT_EQ_FLT(x[1], 99.0F, 1.0e-6F, "slarfg stride unused x1");
        ASSERT_EQ_FLT(x[3], 88.0F, 1.0e-6F, "slarfg stride unused x3");
        ASSERT_EQ_FLT(tau, 1.66666667F, 1.0e-6F, "slarfg stride tau");
    }
}

int main(void) {
    srand(42);
    test_slarfg_basic();
    print_test_summary("slarfg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
