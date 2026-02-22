/* Individual test for icamax_ (index of max |Re|+|Im| for single complex) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern int icamax_(int *n, const float _Complex *cx, int *incx);

static void test_icamax_basic(void) {
    TEST_SUITE("icamax_ basic");

    {
        TEST_CASE("icamax([(1+1i),(3+3i),(2+2i)]) = 2 (1-based, max |Re|+|Im|=6 at index 2)");
        int n = 3, incx = 1;
        float _Complex cx[3] = {
            1.0f + 1.0f * _Complex_I,
            3.0f + 3.0f * _Complex_I,
            2.0f + 2.0f * _Complex_I
        };
        int result = icamax_(&n, cx, &incx);
        ASSERT_EQ_INT(result, 2, "icamax([(1+1i),(3+3i),(2+2i)]) == 2");
    }

    {
        TEST_CASE("icamax([(5+0i)]) = 1");
        int n = 1, incx = 1;
        float _Complex cx[1] = {5.0f + 0.0f * _Complex_I};
        int result = icamax_(&n, cx, &incx);
        ASSERT_EQ_INT(result, 1, "icamax([(5+0i)]) == 1");
    }
}

int main(void) {
    srand(42);
    test_icamax_basic();
    print_test_summary("icamax_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
