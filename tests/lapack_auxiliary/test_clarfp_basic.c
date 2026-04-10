/* Tests for clarfp_ */
#include "../test_common.h"
#include <stdlib.h>

extern void clarfp_(int *n, float _Complex *alpha, float _Complex *x, int *incx, float _Complex *tau);

static void test_clarfp_basic(void) {
    TEST_SUITE("clarfp_ basic");

    TEST_CASE("n=0 returns tau zero");
    {
        int n = 0;
        int incx = 1;
        float _Complex alpha = 3.0F + (4.0F * _Complex_I);
        float _Complex x[1] = {5.0F + (6.0F * _Complex_I)};
        float _Complex tau = -1.0F + (2.0F * _Complex_I);

        clarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(crealf(alpha), 3.0F, 1.0e-6F, "clarfp n=0 alpha real");
        ASSERT_EQ_FLT(cimagf(alpha), 4.0F, 1.0e-6F, "clarfp n=0 alpha imag");
        ASSERT_EQ_FLT(crealf(x[0]), 5.0F, 1.0e-6F, "clarfp n=0 x real");
        ASSERT_EQ_FLT(cimagf(x[0]), 6.0F, 1.0e-6F, "clarfp n=0 x imag");
        ASSERT_EQ_FLT(crealf(tau), 0.0F, 1.0e-6F, "clarfp n=0 tau real");
        ASSERT_EQ_FLT(cimagf(tau), 0.0F, 1.0e-6F, "clarfp n=0 tau imag");
    }

    TEST_CASE("Negative real alpha flips sign with tau two");
    {
        int n = 1;
        int incx = 1;
        float _Complex alpha = -2.5F + (0.0F * _Complex_I);
        float _Complex x[1] = {7.0F + (1.0F * _Complex_I)};
        float _Complex tau = -1.0F + (0.5F * _Complex_I);

        clarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(crealf(alpha), 2.5F, 1.0e-6F, "clarfp negative trivial alpha real");
        ASSERT_EQ_FLT(cimagf(alpha), 0.0F, 1.0e-6F, "clarfp negative trivial alpha imag");
        ASSERT_EQ_FLT(crealf(x[0]), 7.0F, 1.0e-6F, "clarfp negative trivial x real");
        ASSERT_EQ_FLT(cimagf(x[0]), 1.0F, 1.0e-6F, "clarfp negative trivial x imag");
        ASSERT_EQ_FLT(crealf(tau), 2.0F, 1.0e-6F, "clarfp negative trivial tau real");
        ASSERT_EQ_FLT(cimagf(tau), 0.0F, 1.0e-6F, "clarfp negative trivial tau imag");
    }

    TEST_CASE("Complex alpha with zero tail becomes real beta");
    {
        int n = 2;
        int incx = 1;
        float _Complex alpha = 1.0F + (1.0F * _Complex_I);
        float _Complex x[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex tau = 0.0F + (0.0F * _Complex_I);

        clarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(crealf(alpha), 1.41421356F, 1.0e-5F, "clarfp complex alpha real");
        ASSERT_EQ_FLT(cimagf(alpha), 0.0F, 1.0e-6F, "clarfp complex alpha imag");
        ASSERT_EQ_FLT(crealf(x[0]), 0.0F, 1.0e-6F, "clarfp complex alpha x real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-6F, "clarfp complex alpha x imag");
        ASSERT_EQ_FLT(crealf(tau), 0.29289322F, 1.0e-5F, "clarfp complex alpha tau real");
        ASSERT_EQ_FLT(cimagf(tau), -0.70710678F, 1.0e-5F, "clarfp complex alpha tau imag");
    }

    TEST_CASE("Basic real-valued reflector produces nonnegative beta");
    {
        int n = 2;
        int incx = 1;
        float _Complex alpha = 1.0F + (0.0F * _Complex_I);
        float _Complex x[1] = {1.0F + (0.0F * _Complex_I)};
        float _Complex tau = 0.0F + (0.0F * _Complex_I);

        clarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(crealf(alpha), 1.41421356F, 1.0e-5F, "clarfp basic alpha real");
        ASSERT_EQ_FLT(cimagf(alpha), 0.0F, 1.0e-6F, "clarfp basic alpha imag");
        ASSERT_EQ_FLT(crealf(x[0]), -2.41421356F, 1.0e-5F, "clarfp basic x real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-6F, "clarfp basic x imag");
        ASSERT_EQ_FLT(crealf(tau), 0.29289322F, 1.0e-5F, "clarfp basic tau real");
        ASSERT_EQ_FLT(cimagf(tau), 0.0F, 1.0e-6F, "clarfp basic tau imag");
    }

    TEST_CASE("Strided input updates only used elements");
    {
        int n = 3;
        int incx = 2;
        float _Complex alpha = 2.0F + (0.0F * _Complex_I);
        float _Complex x[4] = {1.0F + (0.0F * _Complex_I), 9.0F + (1.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),
                               8.0F + (2.0F * _Complex_I)};
        float _Complex tau = 0.0F + (0.0F * _Complex_I);

        clarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(crealf(alpha), 3.0F, 1.0e-6F, "clarfp stride alpha real");
        ASSERT_EQ_FLT(cimagf(alpha), 0.0F, 1.0e-6F, "clarfp stride alpha imag");
        ASSERT_EQ_FLT(crealf(x[0]), -1.0F, 1.0e-6F, "clarfp stride x0 real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-6F, "clarfp stride x0 imag");
        ASSERT_EQ_FLT(crealf(x[2]), -2.0F, 1.0e-6F, "clarfp stride x2 real");
        ASSERT_EQ_FLT(cimagf(x[2]), 0.0F, 1.0e-6F, "clarfp stride x2 imag");
        ASSERT_EQ_FLT(crealf(x[1]), 9.0F, 1.0e-6F, "clarfp stride unused x1 real");
        ASSERT_EQ_FLT(cimagf(x[1]), 1.0F, 1.0e-6F, "clarfp stride unused x1 imag");
        ASSERT_EQ_FLT(crealf(x[3]), 8.0F, 1.0e-6F, "clarfp stride unused x3 real");
        ASSERT_EQ_FLT(cimagf(x[3]), 2.0F, 1.0e-6F, "clarfp stride unused x3 imag");
        ASSERT_EQ_FLT(crealf(tau), 0.33333333F, 1.0e-6F, "clarfp stride tau real");
        ASSERT_EQ_FLT(cimagf(tau), 0.0F, 1.0e-6F, "clarfp stride tau imag");
    }
}

int main(void) {
    srand(42);
    test_clarfp_basic();
    print_test_summary("clarfp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}