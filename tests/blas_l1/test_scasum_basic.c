/* Individual test for scasum_ (sum |Re|+|Im| for single complex vector) */
#include "../test_common.h"
#include <math.h>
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
}

int main(void) {
    srand(42);
    test_scasum_basic();
    print_test_summary("scasum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
