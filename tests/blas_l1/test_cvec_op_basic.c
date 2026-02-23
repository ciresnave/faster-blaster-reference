/* Individual test for cvec_op_ */
#include "../test_common.h"
#include <stdio.h>

extern void cvec_op_(const int *n, const float _Complex *x, const int *incx, const float _Complex *y, const int *incy,
                     float _Complex *z, const int *incz, float _Complex (*op)(float _Complex, float _Complex));

static float _Complex add_complex(float _Complex a, float _Complex b) {
    return a + b;
}

static void test_cvec_op_basic(void) {
    TEST_CASE("cvec_op: n=3, z = x + y");
    {
        int n = 3, incx = 1, incy = 1, incz = 1;
        float _Complex x[3] = {1.0f + 0.0f * _Complex_I, 0.0f + 1.0f * _Complex_I, 1.0f + 1.0f * _Complex_I};
        float _Complex y[3] = {1.0f + 0.0f * _Complex_I, 0.0f + 1.0f * _Complex_I, 2.0f + 2.0f * _Complex_I};
        float _Complex z[3] = {0.0f, 0.0f, 0.0f};
        cvec_op_(&n, x, &incx, y, &incy, z, &incz, add_complex);
        ASSERT_TRUE(cabsf(z[0] - (2.0f + 0.0f * _Complex_I)) < 1e-5f, "cvec_op z[0] mismatch");
        ASSERT_TRUE(cabsf(z[1] - (0.0f + 2.0f * _Complex_I)) < 1e-5f, "cvec_op z[1] mismatch");
        ASSERT_TRUE(cabsf(z[2] - (3.0f + 3.0f * _Complex_I)) < 1e-5f, "cvec_op z[2] mismatch");
    }

    TEST_CASE("cvec_op: n=1");
    {
        int n = 1, incx = 1, incy = 1, incz = 1;
        float _Complex x[1] = {3.0f + 4.0f * _Complex_I};
        float _Complex y[1] = {1.0f + 1.0f * _Complex_I};
        float _Complex z[1] = {0.0f};
        float _Complex expected = 4.0f + 5.0f * _Complex_I;
        cvec_op_(&n, x, &incx, y, &incy, z, &incz, add_complex);
        ASSERT_TRUE(cabsf(z[0] - expected) < 1e-5f, "cvec_op single element mismatch");
    }

    TEST_CASE("cvec_op: n=2, add zero vectors");
    {
        int n = 2, incx = 1, incy = 1, incz = 1;
        float _Complex x[2] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float _Complex y[2] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float _Complex z[2] = {9.0f + 9.0f * _Complex_I, 9.0f + 9.0f * _Complex_I};
        cvec_op_(&n, x, &incx, y, &incy, z, &incz, add_complex);
        ASSERT_TRUE(cabsf(z[0]) < 1e-5f, "cvec_op add zeros z[0]=0");
        ASSERT_TRUE(cabsf(z[1]) < 1e-5f, "cvec_op add zeros z[1]=0");
    }
}

int main(void) {
    test_cvec_op_basic();
    print_test_summary("cvec_op_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
