/* Individual test for scnrm2_ (Euclidean norm of single complex vector) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern float scnrm2_(int *n, const float _Complex *cx, int *incx);

static void test_scnrm2_basic(void) {
    TEST_SUITE("scnrm2_ basic");

    {
        TEST_CASE("norm([(3+4i)]) = 5.0f");
        int n = 1, incx = 1;
        float _Complex cx[1] = {3.0f + 4.0f * _Complex_I};
        float result = scnrm2_(&n, cx, &incx);
        ASSERT_EQ_FLT(result, 5.0f, 1e-5f, "scnrm2([3+4i]) == 5");
    }

    {
        TEST_CASE("norm([(1+0i),(0+1i)]) = sqrt(2)");
        int n = 2, incx = 1;
        float _Complex cx[2] = {1.0f + 0.0f * _Complex_I, 0.0f + 1.0f * _Complex_I};
        float result = scnrm2_(&n, cx, &incx);
        ASSERT_EQ_FLT(result, 1.41421356f, 1e-5f, "scnrm2([1+0i,0+1i]) == sqrt(2)");
    }
}

int main(void) {
    srand(42);
    test_scnrm2_basic();
    print_test_summary("scnrm2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
