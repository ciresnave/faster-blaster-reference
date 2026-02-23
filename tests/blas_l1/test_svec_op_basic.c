/* Individual test for svec_op_ */
#include "../test_common.h"
#include <stdio.h>

extern void svec_op_(const int *n, const float *x, const int *incx, const float *y, const int *incy, float *z,
                     const int *incz, float (*op)(float, float));

static float add_floats(float a, float b) {
    return a + b;
}

static void test_svec_op_basic(void) {
    TEST_CASE("svec_op: n=3, z = x + y -> [5,7,9]");
    {
        int n = 3, incx = 1, incy = 1, incz = 1;
        float x[3] = {1.0f, 2.0f, 3.0f};
        float y[3] = {4.0f, 5.0f, 6.0f};
        float z[3] = {0.0f, 0.0f, 0.0f};
        float expected[3] = {5.0f, 7.0f, 9.0f};
        svec_op_(&n, x, &incx, y, &incy, z, &incz, add_floats);
        ASSERT_TRUE(compare_float_array(z, expected, 3, 1e-6f), "svec_op add [5,7,9] mismatch");
    }

    TEST_CASE("svec_op: n=1");
    {
        int n = 1, incx = 1, incy = 1, incz = 1;
        float x[1] = {3.0f};
        float y[1] = {7.0f};
        float z[1] = {0.0f};
        svec_op_(&n, x, &incx, y, &incy, z, &incz, add_floats);
        ASSERT_EQ_FLT(z[0], 10.0f, 1e-6f, "svec_op single element 3+7=10");
    }

    TEST_CASE("svec_op: n=4, z = x + y");
    {
        int n = 4, incx = 1, incy = 1, incz = 1;
        float x[4] = {1.0f, 0.0f, -1.0f, 2.0f};
        float y[4] = {0.0f, 1.0f, 1.0f, 3.0f};
        float z[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float expected[4] = {1.0f, 1.0f, 0.0f, 5.0f};
        svec_op_(&n, x, &incx, y, &incy, z, &incz, add_floats);
        ASSERT_TRUE(compare_float_array(z, expected, 4, 1e-6f), "svec_op n=4 add mismatch");
    }
}

int main(void) {
    test_svec_op_basic();
    print_test_summary("svec_op_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
