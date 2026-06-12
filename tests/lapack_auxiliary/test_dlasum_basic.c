/* Deterministic tests for dlasum_. */
#include "../test_common.h"
#include <stdlib.h>

extern double dlasum_(const int *n, const double *x, const int *incx);

static void test_dlasum_basic(void) {
    TEST_SUITE("dlasum_ basic");

    TEST_CASE("sums absolute values with unit stride");
    {
        int n = 3;
        int incx = 1;
        double x[3] = {1.5, -2.0, 3.25};

        ASSERT_EQ_DBL(dlasum_(&n, x, &incx), 6.75, 1.0e-12, "dlasum_ unit stride sum");
    }

    TEST_CASE("honors non-unit strides");
    {
        int n = 2;
        int incx = 2;
        double x[3] = {-1.0, 100.0, 4.5};

        ASSERT_EQ_DBL(dlasum_(&n, x, &incx), 5.5, 1.0e-12, "dlasum_ strided sum");
    }

    TEST_CASE("non-positive length or stride returns zero");
    {
        int zero_n = 0;
        int negative_n = -2;
        int unit_stride = 1;
        int zero_stride = 0;
        int negative_stride = -1;

        ASSERT_EQ_DBL(dlasum_(&zero_n, NULL, &unit_stride), 0.0, 0.0, "dlasum_ zero length");
        ASSERT_EQ_DBL(dlasum_(&negative_n, NULL, &unit_stride), 0.0, 0.0, "dlasum_ negative length");
        ASSERT_EQ_DBL(dlasum_(&zero_n, NULL, &zero_stride), 0.0, 0.0, "dlasum_ zero length and stride");
        ASSERT_EQ_DBL(dlasum_(&zero_n, NULL, &negative_stride), 0.0, 0.0, "dlasum_ zero length negative stride");
    }

    TEST_CASE("positive length with non-positive stride also returns zero");
    {
        int n = 3;
        int zero_stride = 0;
        int negative_stride = -1;
        double x[3] = {1.0, -2.0, 3.0};

        ASSERT_EQ_DBL(dlasum_(&n, x, &zero_stride), 0.0, 0.0, "dlasum_ zero stride");
        ASSERT_EQ_DBL(dlasum_(&n, x, &negative_stride), 0.0, 0.0, "dlasum_ negative stride");
    }
}

int main(void) {
    srand(42);
    test_dlasum_basic();
    print_test_summary("dlasum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}