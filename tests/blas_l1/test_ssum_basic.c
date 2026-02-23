/* Individual test for ssum_ */
#include "../test_common.h"
#include <stdio.h>

extern float ssum_(const int *n, const float *x, const int *incx);

static void test_ssum_basic(void) {
    TEST_CASE("ssum: x=[1,2,3,4] -> 10.0");
    {
        int n = 4, incx = 1;
        float x[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float result = ssum_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 10.0f, 1e-6f, "ssum [1,2,3,4] should return 10.0");
    }

    TEST_CASE("ssum: n=0 -> 0.0");
    {
        int n = 0, incx = 1;
        float x[1] = {5.0f};
        float result = ssum_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 0.0f, 1e-6f, "ssum n=0 should return 0.0");
    }

    TEST_CASE("ssum: single element");
    {
        int n = 1, incx = 1;
        float x[1] = {7.0f};
        float result = ssum_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 7.0f, 1e-6f, "ssum single element");
    }
}

int main(void) {
    test_ssum_basic();
    print_test_summary("ssum_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
