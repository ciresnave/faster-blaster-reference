/* Tests for slarfp_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slarfp_(const int *n, float *alpha, float *x, const int *incx, float *tau);

static void test_slarfp_basic(void) {
    TEST_SUITE("slarfp_ basic");

    TEST_CASE("n=0 returns tau zero");
    {
        int n = 0;
        int incx = 1;
        float alpha = 3.0F;
        float x[1] = {5.0F};
        float tau = -1.0F;

        slarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(alpha, 3.0F, 1.0e-6F, "slarfp n=0 alpha");
        ASSERT_EQ_FLT(x[0], 5.0F, 1.0e-6F, "slarfp n=0 x");
        ASSERT_EQ_FLT(tau, 0.0F, 1.0e-6F, "slarfp n=0 tau");
    }

    TEST_CASE("n=1 with positive alpha is identity reflector");
    {
        int n = 1;
        int incx = 1;
        float alpha = 2.5F;
        float x[1] = {7.0F};
        float tau = -1.0F;

        slarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(alpha, 2.5F, 1.0e-6F, "slarfp positive trivial alpha");
        ASSERT_EQ_FLT(x[0], 7.0F, 1.0e-6F, "slarfp positive trivial x");
        ASSERT_EQ_FLT(tau, 0.0F, 1.0e-6F, "slarfp positive trivial tau");
    }

    TEST_CASE("n=1 with negative alpha flips sign and tau two");
    {
        int n = 1;
        int incx = 1;
        float alpha = -2.5F;
        float x[1] = {7.0F};
        float tau = -1.0F;

        slarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(alpha, 2.5F, 1.0e-6F, "slarfp negative trivial alpha");
        ASSERT_EQ_FLT(x[0], 7.0F, 1.0e-6F, "slarfp negative trivial x");
        ASSERT_EQ_FLT(tau, 2.0F, 1.0e-6F, "slarfp negative trivial tau");
    }

    TEST_CASE("Zero tail with negative alpha clears x and tau two");
    {
        int n = 3;
        int incx = 1;
        float alpha = -4.0F;
        float x[2] = {1.0F, -2.0F};
        float tau = 0.0F;

        x[0] = 0.0F;
        x[1] = 0.0F;
        slarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(alpha, 4.0F, 1.0e-6F, "slarfp zero tail alpha");
        ASSERT_EQ_FLT(x[0], 0.0F, 1.0e-6F, "slarfp zero tail x0");
        ASSERT_EQ_FLT(x[1], 0.0F, 1.0e-6F, "slarfp zero tail x1");
        ASSERT_EQ_FLT(tau, 2.0F, 1.0e-6F, "slarfp zero tail tau");
    }

    TEST_CASE("Basic two-element reflector produces nonnegative beta");
    {
        int n = 2;
        int incx = 1;
        float alpha = 1.0F;
        float x[1] = {1.0F};
        float tau = 0.0F;

        slarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(alpha, 1.41421356F, 1.0e-5F, "slarfp basic alpha");
        ASSERT_EQ_FLT(x[0], -2.41421356F, 1.0e-5F, "slarfp basic x");
        ASSERT_EQ_FLT(tau, 0.29289322F, 1.0e-5F, "slarfp basic tau");
    }

    TEST_CASE("Strided input updates only used elements");
    {
        int n = 3;
        int incx = 2;
        float alpha = 2.0F;
        float x[4] = {1.0F, 99.0F, 2.0F, 88.0F};
        float tau = 0.0F;

        slarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(alpha, 3.0F, 1.0e-6F, "slarfp stride alpha");
        ASSERT_EQ_FLT(x[0], -1.0F, 1.0e-6F, "slarfp stride x0");
        ASSERT_EQ_FLT(x[2], -2.0F, 1.0e-6F, "slarfp stride x2");
        ASSERT_EQ_FLT(x[1], 99.0F, 1.0e-6F, "slarfp stride unused x1");
        ASSERT_EQ_FLT(x[3], 88.0F, 1.0e-6F, "slarfp stride unused x3");
        ASSERT_EQ_FLT(tau, 0.33333333F, 1.0e-6F, "slarfp stride tau");
    }
}

int main(void) {
    srand(42);
    test_slarfp_basic();
    print_test_summary("slarfp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
