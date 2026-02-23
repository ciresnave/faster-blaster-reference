/* Individual test for sprod_ */
#include "../test_common.h"
#include <stdio.h>

extern float sprod_(const int *n, const float *x, const int *incx);

static void test_sprod_basic(void) {
    TEST_CASE("sprod: x=[1,2,3,4] -> 24.0");
    {
        int n = 4, incx = 1;
        float x[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float result = sprod_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 24.0f, 1e-6f, "sprod [1,2,3,4] should return 24.0");
    }

    TEST_CASE("sprod: n=0 -> 1.0 (identity)");
    {
        int n = 0, incx = 1;
        float x[1] = {5.0f};
        float result = sprod_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 1.0f, 1e-6f, "sprod n=0 should return identity 1.0");
    }

    TEST_CASE("sprod: single element");
    {
        int n = 1, incx = 1;
        float x[1] = {7.0f};
        float result = sprod_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 7.0f, 1e-6f, "sprod single element");
    }
}

int main(void) {
    test_sprod_basic();
    print_test_summary("sprod_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
