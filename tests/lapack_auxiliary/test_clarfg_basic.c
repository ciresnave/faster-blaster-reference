/* Tests for clarfg_ */
#include "../test_common.h"
#include <stdlib.h>

extern void clarfg_(int *n, float _Complex *alpha, float _Complex *x, int *incx, float _Complex *tau);

static void test_clarfg_basic(void) {
    TEST_SUITE("clarfg_ basic");

    TEST_CASE("Trivial n=1 leaves alpha unchanged");
    {
        int n = 1;
        int incx = 1;
        float _Complex alpha = 2.0F + (3.0F * _Complex_I);
        float _Complex x[1] = {7.0F + (1.0F * _Complex_I)};
        float _Complex tau = -1.0F + (0.5F * _Complex_I);

        clarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(crealf(alpha), 2.0F, 1.0e-6F, "clarfg trivial alpha real");
        ASSERT_EQ_FLT(cimagf(alpha), 3.0F, 1.0e-6F, "clarfg trivial alpha imag");
        ASSERT_EQ_FLT(crealf(x[0]), 7.0F, 1.0e-6F, "clarfg trivial x real");
        ASSERT_EQ_FLT(cimagf(x[0]), 1.0F, 1.0e-6F, "clarfg trivial x imag");
        ASSERT_EQ_FLT(crealf(tau), 0.0F, 1.0e-6F, "clarfg trivial tau real");
        ASSERT_EQ_FLT(cimagf(tau), 0.0F, 1.0e-6F, "clarfg trivial tau imag");
    }

    TEST_CASE("Basic real-valued input matches reference values");
    {
        int n = 2;
        int incx = 1;
        float _Complex alpha = 1.0F + (0.0F * _Complex_I);
        float _Complex x[1] = {1.0F + (0.0F * _Complex_I)};
        float _Complex tau = 0.0F + (0.0F * _Complex_I);

        clarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(crealf(alpha), -1.41421356F, 1.0e-5F, "clarfg basic alpha real");
        ASSERT_EQ_FLT(cimagf(alpha), 0.0F, 1.0e-5F, "clarfg basic alpha imag");
        ASSERT_EQ_FLT(crealf(x[0]), 0.41421356F, 1.0e-5F, "clarfg basic x real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-5F, "clarfg basic x imag");
        ASSERT_EQ_FLT(crealf(tau), 1.70710678F, 1.0e-5F, "clarfg basic tau real");
        ASSERT_EQ_FLT(cimagf(tau), 0.0F, 1.0e-5F, "clarfg basic tau imag");
    }

    TEST_CASE("Complex alpha with zero tail becomes real beta");
    {
        int n = 2;
        int incx = 1;
        float _Complex alpha = 1.0F + (1.0F * _Complex_I);
        float _Complex x[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex tau = 0.0F + (0.0F * _Complex_I);

        clarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(crealf(alpha), -1.41421356F, 1.0e-5F, "clarfg complex alpha real");
        ASSERT_EQ_FLT(cimagf(alpha), 0.0F, 1.0e-5F, "clarfg complex alpha imag");
        ASSERT_EQ_FLT(crealf(x[0]), 0.0F, 1.0e-6F, "clarfg complex alpha x real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-6F, "clarfg complex alpha x imag");
        ASSERT_EQ_FLT(crealf(tau), 1.70710678F, 1.0e-5F, "clarfg complex alpha tau real");
        ASSERT_EQ_FLT(cimagf(tau), -0.70710678F, 1.0e-5F, "clarfg complex alpha tau imag");
    }

    TEST_CASE("Strided input updates only used elements");
    {
        int n = 3;
        int incx = 2;
        float _Complex alpha = 2.0F + (0.0F * _Complex_I);
        float _Complex x[4] = {1.0F + (0.0F * _Complex_I), 9.0F + (1.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),
                               8.0F + (2.0F * _Complex_I)};
        float _Complex tau = 0.0F + (0.0F * _Complex_I);

        clarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(crealf(alpha), -3.0F, 1.0e-6F, "clarfg stride alpha real");
        ASSERT_EQ_FLT(cimagf(alpha), 0.0F, 1.0e-6F, "clarfg stride alpha imag");
        ASSERT_EQ_FLT(crealf(x[0]), 0.2F, 1.0e-6F, "clarfg stride x0 real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-6F, "clarfg stride x0 imag");
        ASSERT_EQ_FLT(crealf(x[2]), 0.4F, 1.0e-6F, "clarfg stride x2 real");
        ASSERT_EQ_FLT(cimagf(x[2]), 0.0F, 1.0e-6F, "clarfg stride x2 imag");
        ASSERT_EQ_FLT(crealf(x[1]), 9.0F, 1.0e-6F, "clarfg stride unused x1 real");
        ASSERT_EQ_FLT(cimagf(x[1]), 1.0F, 1.0e-6F, "clarfg stride unused x1 imag");
        ASSERT_EQ_FLT(crealf(x[3]), 8.0F, 1.0e-6F, "clarfg stride unused x3 real");
        ASSERT_EQ_FLT(cimagf(x[3]), 2.0F, 1.0e-6F, "clarfg stride unused x3 imag");
        ASSERT_EQ_FLT(crealf(tau), 1.66666667F, 1.0e-6F, "clarfg stride tau real");
        ASSERT_EQ_FLT(cimagf(tau), 0.0F, 1.0e-6F, "clarfg stride tau imag");
    }
}

int main(void) {
    srand(42);
    test_clarfg_basic();
    print_test_summary("clarfg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
