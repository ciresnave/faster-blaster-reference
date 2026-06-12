/* Individual test for scasum_ (sum |Re|+|Im| for single complex vector) */
#include "../test_common.h"
#include <stdio.h>

extern float scasum_(int *n, const float _Complex *cx, int *incx);

static void test_scasum_basic(void) {
    TEST_SUITE("scasum_ basic");

    {
        TEST_CASE("scasum([(1+1i),(2+3i)]) = |1|+|1|+|2|+|3| = 7.0f");
        int n = 2, incx = 1;
        float _Complex cx[2] = {1.0f + 1.0f * _Complex_I, 2.0f + 3.0f * _Complex_I};
        float result = scasum_(&n, cx, &incx);
        ASSERT_EQ_FLT(result, 7.0f, 1e-5f, "scasum([(1+1i),(2+3i)]) == 7");
    }

    {
        TEST_CASE("scasum([(3+4i)]) = |3|+|4| = 7.0f");
        int n = 1, incx = 1;
        float _Complex cx[1] = {3.0f + 4.0f * _Complex_I};
        float result = scasum_(&n, cx, &incx);
        ASSERT_EQ_FLT(result, 7.0f, 1e-5f, "scasum([3+4i]) == 7");
    }

    {
        TEST_CASE("scasum zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        float _Complex cx[1] = {NAN - (INFINITY * _Complex_I)};
        float result = scasum_(&n, cx, &incx);

        ASSERT_EQ_FLT(result, 0.0f, 1e-6f, "scasum zero length == 0");
    }

    {
        TEST_CASE("scasum honors non-unit stride");
        int n = 2;
        int incx = 2;
        float _Complex cx[3] = {1.0f + 2.0f * _Complex_I, 20.0f + 0.0f * _Complex_I, -3.0f + 4.0f * _Complex_I};
        float result = scasum_(&n, cx, &incx);

        ASSERT_EQ_FLT(result, 10.0f, 1e-5f, "scasum non-unit stride == 10");
    }

    {
        TEST_CASE("scasum invalid nonpositive stride returns zero");
        int n = 2;
        int incx = 0;
        float _Complex cx[2] = {1.0f + 2.0f * _Complex_I, -3.0f + 4.0f * _Complex_I};
        float result = scasum_(&n, cx, &incx);

        ASSERT_EQ_FLT(result, 0.0f, 1e-6f, "scasum invalid stride == 0");
    }

    {
        TEST_CASE("scasum offset subset with embedded window sums only selected entries");
        int n = 2;
        int incx = 2;
        float _Complex cx[5] = {9.0f + 0.0f * _Complex_I, 1.0f - 2.0f * _Complex_I, -7.0f + 0.0f * _Complex_I,
                                -3.0f + 4.0f * _Complex_I, 6.0f + 0.0f * _Complex_I};
        float result = scasum_(&n, &cx[1], &incx);

        ASSERT_EQ_FLT(result, 10.0f, 1e-5f, "scasum offset subset == 10");
    }
}

int main(void) {
    srand(42);
    test_scasum_basic();
    print_test_summary("scasum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
