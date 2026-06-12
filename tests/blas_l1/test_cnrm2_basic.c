/* Individual test for cnrm2_ */
#include "../test_common.h"
#include <stdio.h>

extern float cnrm2_(const int *n, const float _Complex *x, const int *incx);

static void test_cnrm2_basic(void) {
    TEST_CASE("cnrm2: x=[3+4i] -> 5.0");
    {
        int n = 1, incx = 1;
        float _Complex x[1] = {3.0f + 4.0f * _Complex_I};
        float result = cnrm2_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 5.0f, 1e-6f, "cnrm2 |3+4i| should be 5.0");
    }

    TEST_CASE("cnrm2: x=[1+0i, 0+1i] -> sqrt(2)");
    {
        int n = 2, incx = 1;
        float _Complex x[2] = {1.0f + 0.0f * _Complex_I, 0.0f + 1.0f * _Complex_I};
        float result = cnrm2_(&n, x, &incx);
        ASSERT_TRUE(fabsf(result - 1.41421f) < 1e-4f, "cnrm2 sqrt(2) mismatch");
    }

    TEST_CASE("cnrm2: zero vector -> 0.0");
    {
        int n = 3, incx = 1;
        float _Complex x[3] = {0.0f, 0.0f, 0.0f};
        float result = cnrm2_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 0.0f, 1e-6f, "cnrm2 zero vector should be 0.0");
    }

    TEST_CASE("cnrm2: zero length quick return ignores IEEE sentinels");
    {
        int n = 0;
        int incx = 1;
        float _Complex x[1] = {NAN - (INFINITY * _Complex_I)};
        float result = cnrm2_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "cnrm2 zero length should be 0.0");
    }

    TEST_CASE("cnrm2: non-unit stride honors selected entries only");
    {
        int n = 2;
        int incx = 2;
        float _Complex x[3] = {3.0F + (4.0F * _Complex_I), 20.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float result = cnrm2_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 5.0F, 1.0e-5F, "cnrm2 non-unit stride should be 5.0");
    }

    TEST_CASE("cnrm2: invalid nonpositive stride returns zero");
    {
        int n = 2;
        int incx = 0;
        float _Complex x[2] = {3.0F + (4.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float result = cnrm2_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "cnrm2 invalid stride should be 0.0");
    }

    TEST_CASE("cnrm2: offset subset uses only the embedded window");
    {
        int n = 2;
        int incx = 2;
        float _Complex x[5] = {9.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 7.0F + (0.0F * _Complex_I),
                               0.0F + (3.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        float result = cnrm2_(&n, &x[1], &incx);
        ASSERT_EQ_FLT(result, 3.6055513F, 1.0e-5F, "cnrm2 offset subset should be sqrt(13)");
    }

    TEST_CASE("cnrm2: large components stay finite and accurate");
    {
        int n = 1;
        int incx = 1;
        float _Complex x[1] = {3.0e37F + (4.0e37F * _Complex_I)};
        float result = cnrm2_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 5.0e37F, 1.0e33F, "cnrm2 large magnitude should stay finite");
    }
}

int main(void) {
    test_cnrm2_basic();
    print_test_summary("cnrm2_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
