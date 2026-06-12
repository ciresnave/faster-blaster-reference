/* Individual test for znrm2_ */
#include "../test_common.h"
#include <stdio.h>

extern double znrm2_(const int *n, const double _Complex *x, const int *incx);

static void test_znrm2_basic(void) {
    TEST_CASE("znrm2: x=[3+4i] -> 5.0");
    {
        int n = 1, incx = 1;
        double _Complex x[1] = {3.0 + 4.0 * _Complex_I};
        double result = znrm2_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 5.0, 1e-10, "znrm2 |3+4i| should be 5.0");
    }

    TEST_CASE("znrm2: x=[1+0i, 0+1i] -> sqrt(2)");
    {
        int n = 2, incx = 1;
        double _Complex x[2] = {1.0 + 0.0 * _Complex_I, 0.0 + 1.0 * _Complex_I};
        double result = znrm2_(&n, x, &incx);
        ASSERT_TRUE(fabs(result - 1.41421356237) < 1e-10, "znrm2 sqrt(2) mismatch");
    }

    TEST_CASE("znrm2: zero vector -> 0.0");
    {
        int n = 3, incx = 1;
        double _Complex x[3] = {0.0, 0.0, 0.0};
        double result = znrm2_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 0.0, 1e-10, "znrm2 zero vector should be 0.0");
    }

    TEST_CASE("znrm2: zero length quick return ignores IEEE sentinels");
    {
        int n = 0;
        int incx = 1;
        double _Complex x[1] = {NAN - (INFINITY * _Complex_I)};
        double result = znrm2_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "znrm2 zero length should be 0.0");
    }

    TEST_CASE("znrm2: non-unit stride honors selected entries only");
    {
        int n = 2;
        int incx = 2;
        double _Complex x[3] = {3.0 + (4.0 * _Complex_I), 20.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double result = znrm2_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 5.0, 1.0e-12, "znrm2 non-unit stride should be 5.0");
    }

    TEST_CASE("znrm2: invalid nonpositive stride returns zero");
    {
        int n = 2;
        int incx = 0;
        double _Complex x[2] = {3.0 + (4.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double result = znrm2_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "znrm2 invalid stride should be 0.0");
    }

    TEST_CASE("znrm2: offset subset uses only the embedded window");
    {
        int n = 2;
        int incx = 2;
        double _Complex x[5] = {9.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 7.0 + (0.0 * _Complex_I),
                                0.0 + (3.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        double result = znrm2_(&n, &x[1], &incx);
        ASSERT_EQ_DBL(result, 3.605551275463989, 1.0e-12, "znrm2 offset subset should be sqrt(13)");
    }

    TEST_CASE("znrm2: large components stay finite and accurate");
    {
        int n = 1;
        int incx = 1;
        double _Complex x[1] = {3.0e307 + (4.0e307 * _Complex_I)};
        double result = znrm2_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 5.0e307, 1.0e292, "znrm2 large magnitude should stay finite");
    }
}

int main(void) {
    test_znrm2_basic();
    print_test_summary("znrm2_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
