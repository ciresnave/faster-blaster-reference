/* Deterministic tests for slasum_. */
#include "../test_common.h"
#include <stdlib.h>

extern float slasum_(const int *n, const float *x, const int *incx);

static void test_slasum_basic(void) {
    TEST_SUITE("slasum_ basic");

    TEST_CASE("sums absolute values with unit stride");
    {
        int n = 3;
        int incx = 1;
        float x[3] = {1.5F, -2.0F, 3.25F};

        ASSERT_EQ_FLT(slasum_(&n, x, &incx), 6.75F, 1.0e-6F, "slasum_ unit stride sum");
    }

    TEST_CASE("honors non-unit strides");
    {
        int n = 2;
        int incx = 2;
        float x[3] = {-1.0F, 100.0F, 4.5F};

        ASSERT_EQ_FLT(slasum_(&n, x, &incx), 5.5F, 1.0e-6F, "slasum_ strided sum");
    }

    TEST_CASE("non-positive length or stride returns zero");
    {
        int zero_n = 0;
        int negative_n = -2;
        int unit_stride = 1;
        int zero_stride = 0;
        int negative_stride = -1;

        ASSERT_EQ_FLT(slasum_(&zero_n, NULL, &unit_stride), 0.0F, 0.0F, "slasum_ zero length");
        ASSERT_EQ_FLT(slasum_(&negative_n, NULL, &unit_stride), 0.0F, 0.0F, "slasum_ negative length");
        ASSERT_EQ_FLT(slasum_(&zero_n, NULL, &zero_stride), 0.0F, 0.0F, "slasum_ zero length and stride");
        ASSERT_EQ_FLT(slasum_(&zero_n, NULL, &negative_stride), 0.0F, 0.0F, "slasum_ zero length negative stride");
    }

    TEST_CASE("positive length with non-positive stride also returns zero");
    {
        int n = 3;
        int zero_stride = 0;
        int negative_stride = -1;
        float x[3] = {1.0F, -2.0F, 3.0F};

        ASSERT_EQ_FLT(slasum_(&n, x, &zero_stride), 0.0F, 0.0F, "slasum_ zero stride");
        ASSERT_EQ_FLT(slasum_(&n, x, &negative_stride), 0.0F, 0.0F, "slasum_ negative stride");
    }
}

int main(void) {
    srand(42);
    test_slasum_basic();
    print_test_summary("slasum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}