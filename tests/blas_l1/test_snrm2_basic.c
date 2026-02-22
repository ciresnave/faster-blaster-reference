/* Individual test for snrm2_ (single float Euclidean norm) */
#include "../test_common.h"
#include <stdio.h>

extern float snrm2_(int *n, const float *sx, int *incx);

static void test_snrm2_basic(void) {
    TEST_SUITE("snrm2_ basic");

    {
        TEST_CASE("norm([3,4]) = 5.0f");
        int n = 2, incx = 1;
        float sx[2] = {3.0f, 4.0f};
        float result = snrm2_(&n, sx, &incx);
        ASSERT_EQ_FLT(result, 5.0f, 1e-5f, "snrm2([3,4]) == 5");
    }

    {
        TEST_CASE("norm([1,1,1,1]) = 2.0f");
        int n = 4, incx = 1;
        float sx[4] = {1.0f, 1.0f, 1.0f, 1.0f};
        float result = snrm2_(&n, sx, &incx);
        ASSERT_EQ_FLT(result, 2.0f, 1e-5f, "snrm2([1,1,1,1]) == 2");
    }
}

int main(void) {
    srand(42);
    test_snrm2_basic();
    print_test_summary("snrm2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
