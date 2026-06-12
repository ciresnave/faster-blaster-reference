/* Individual test for caxpy_ (single complex AXPY) */
#include "../test_common.h"
#include <stdio.h>
#include <string.h>

extern void caxpy_(int *n, const float _Complex *ca, const float _Complex *cx, int *incx, float _Complex *cy,
                   int *incy);

static void assert_complex_close_f(float _Complex actual, float _Complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_complex_ieee_equal_f(float _Complex actual, float _Complex expected, float tol, const char *label) {
    ASSERT_TRUE(ieee_equal_complex_float(actual, expected, tol), label);
}

static void test_caxpy_basic(void) {
    TEST_SUITE("caxpy_ basic");

    {
        TEST_CASE("n=2, alpha=2+0i, x=[(1+1i),(2+2i)], y=[(3+0i),(4+0i)]");
        int n = 2;
        int incx = 1;
        int incy = 1;
        float _Complex alpha = 2.0f + (0.0f * _Complex_I);
        float _Complex cx[2] = {1.0f + (1.0f * _Complex_I), 2.0f + (2.0f * _Complex_I)};
        float _Complex cy[2] = {3.0f + (0.0f * _Complex_I), 4.0f + (0.0f * _Complex_I)};
        float _Complex exp0 = 5.0f + (2.0f * _Complex_I);
        float _Complex exp1 = 8.0f + (4.0f * _Complex_I);

        caxpy_(&n, &alpha, cx, &incx, cy, &incy);
        assert_complex_close_f(cy[0], exp0, 1.0e-6f, "cy[0]");
        assert_complex_close_f(cy[1], exp1, 1.0e-6f, "cy[1]");
    }

    {
        TEST_CASE("n=1, alpha=1+1i, x=[(1+0i)], y=[(0+0i)]");
        int n = 1;
        int incx = 1;
        int incy = 1;
        float _Complex alpha = 1.0f + (1.0f * _Complex_I);
        float _Complex cx[1] = {1.0f + (0.0f * _Complex_I)};
        float _Complex cy[1] = {0.0f + (0.0f * _Complex_I)};
        float _Complex expected = 1.0f + (1.0f * _Complex_I);

        caxpy_(&n, &alpha, cx, &incx, cy, &incy);
        assert_complex_close_f(cy[0], expected, 1.0e-6f, "single element");
    }

    {
        TEST_CASE("zero alpha leaves y unchanged");
        int n = 3;
        int incx = 1;
        int incy = 1;
        float _Complex alpha = 0.0f + (0.0f * _Complex_I);
        float _Complex cx[3] = {1.0f + (2.0f * _Complex_I), -3.0f + (0.5f * _Complex_I), 2.0f - (1.0f * _Complex_I)};
        float _Complex cy[3] = {0.5f - (1.0f * _Complex_I), 4.0f + (2.0f * _Complex_I), -2.0f + (3.0f * _Complex_I)};
        float _Complex expected[3];

        memcpy(expected, cy, sizeof(cy));
        caxpy_(&n, &alpha, cx, &incx, cy, &incy);
        assert_complex_close_f(cy[0], expected[0], 1.0e-6f, "zero alpha[0]");
        assert_complex_close_f(cy[1], expected[1], 1.0e-6f, "zero alpha[1]");
        assert_complex_close_f(cy[2], expected[2], 1.0e-6f, "zero alpha[2]");
    }

    {
        TEST_CASE("special IEEE values propagate elementwise");
        int n = 3;
        int incx = 1;
        int incy = 1;
        float _Complex alpha = 1.0f + (0.0f * _Complex_I);
        float _Complex cx[3] = {NAN + (1.0f * _Complex_I), 2.0f + (NAN * _Complex_I),
                                FLT_TRUE_MIN - (FLT_TRUE_MIN * _Complex_I)};
        float _Complex cy[3] = {1.0f + (2.0f * _Complex_I), -3.0f + (4.0f * _Complex_I), 0.0f + (0.0f * _Complex_I)};
        float _Complex expected[3] = {NAN + (NAN * _Complex_I), NAN + (NAN * _Complex_I),
                                      FLT_TRUE_MIN - (FLT_TRUE_MIN * _Complex_I)};

        caxpy_(&n, &alpha, cx, &incx, cy, &incy);
        ASSERT_TRUE(compare_complex_float_array_ieee(cy, expected, n, 0.0f), "caxpy IEEE propagation");
    }

    {
        TEST_CASE("zero length quick return preserves IEEE sentinels");
        int n = 0;
        int incx = 1;
        int incy = 1;
        float _Complex alpha = 2.0f - (1.0f * _Complex_I);
        float _Complex cx[1] = {3.0f + (4.0f * _Complex_I)};
        float _Complex cy[2] = {NAN - (0.0f * _Complex_I), INFINITY - (INFINITY * _Complex_I)};
        float _Complex expected[2] = {NAN - (0.0f * _Complex_I), INFINITY - (INFINITY * _Complex_I)};

        caxpy_(&n, &alpha, cx, &incx, cy, &incy);
        assert_complex_ieee_equal_f(cy[0], expected[0], 0.0f, "caxpy quick return[0]");
        assert_complex_ieee_equal_f(cy[1], expected[1], 0.0f, "caxpy quick return[1]");
    }

    {
        TEST_CASE("negative strides update reversed vectors correctly");
        int n = 2;
        int incx = -2;
        int incy = -2;
        float _Complex alpha = 1.0f - (0.5f * _Complex_I);
        float _Complex cx_storage[3] = {1.0f + (1.0f * _Complex_I), 20.0f + (0.0f * _Complex_I),
                                        2.0f - (1.0f * _Complex_I)};
        float _Complex cy_storage[3] = {0.5f + (0.0f * _Complex_I), 30.0f + (0.0f * _Complex_I),
                                        -1.0f + (2.0f * _Complex_I)};

        caxpy_(&n, &alpha, cx_storage, &incx, cy_storage, &incy);
        assert_complex_close_f(cy_storage[2], 0.5f + (0.0f * _Complex_I), 1.0e-6f, "neg stride first");
        assert_complex_close_f(cy_storage[0], 2.0f + (0.5f * _Complex_I), 1.0e-6f, "neg stride second");
        assert_complex_close_f(cy_storage[1], 30.0f + (0.0f * _Complex_I), 1.0e-6f, "neg stride guard");
    }

    {
        TEST_CASE("offset windows update only the embedded subset");
        int n = 2;
        int incx = 2;
        int incy = 2;
        float _Complex alpha = -0.5f + (1.0f * _Complex_I);
        float _Complex cx_storage[5] = {9.0f + (9.0f * _Complex_I), 1.0f + (0.0f * _Complex_I),
                                        -7.0f + (4.0f * _Complex_I), -2.0f + (1.0f * _Complex_I),
                                        6.0f - (3.0f * _Complex_I)};
        float _Complex cy_storage[5] = {8.0f + (8.0f * _Complex_I), 0.5f - (0.5f * _Complex_I),
                                        7.0f + (7.0f * _Complex_I), 1.0f + (2.0f * _Complex_I),
                                        -3.0f + (0.0f * _Complex_I)};

        caxpy_(&n, &alpha, &cx_storage[1], &incx, &cy_storage[1], &incy);
        assert_complex_close_f(cy_storage[1], 0.0f + (0.5f * _Complex_I), 1.0e-6f, "offset first");
        assert_complex_close_f(cy_storage[3], 1.0f - (0.5f * _Complex_I), 1.0e-6f, "offset second");
        assert_complex_close_f(cy_storage[0], 8.0f + (8.0f * _Complex_I), 1.0e-6f, "offset guard before");
        assert_complex_close_f(cy_storage[2], 7.0f + (7.0f * _Complex_I), 1.0e-6f, "offset guard middle");
        assert_complex_close_f(cy_storage[4], -3.0f + (0.0f * _Complex_I), 1.0e-6f, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_caxpy_basic();
    print_test_summary("caxpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
