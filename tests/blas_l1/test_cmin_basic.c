/* Individual test for cmin_ */
#include "../test_common.h"
#include <stdio.h>

extern float cmin_(const int *n, const float _Complex *x, const int *incx);

static void test_cmin_basic(void) {
    TEST_CASE("cmin: x=[3+0i, 1+0i, 2+2i] min magnitude=1.0");
    {
        int n = 3, incx = 1;
        float _Complex x[3] = {3.0f + 0.0f * _Complex_I, 1.0f + 0.0f * _Complex_I, 2.0f + 2.0f * _Complex_I};
        float result = cmin_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 1.0f, 1e-6f, "cmin: |1+0i|=1 should be min");
    }

    TEST_CASE("cmin: x=[3+4i, 1+0i, 2+0i] min magnitude=1.0");
    {
        int n = 3, incx = 1;
        float _Complex x[3] = {3.0f + 4.0f * _Complex_I, 1.0f + 0.0f * _Complex_I, 2.0f + 0.0f * _Complex_I};
        float result = cmin_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 1.0f, 1e-6f, "cmin: |1+0i|=1 should be min");
    }

    TEST_CASE("cmin: single element");
    {
        int n = 1, incx = 1;
        float _Complex x[1] = {3.0f + 4.0f * _Complex_I};
        float result = cmin_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 5.0f, 1e-6f, "cmin single element |3+4i|=5");
    }
}

int main(void) {
    test_cmin_basic();
    print_test_summary("cmin_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
