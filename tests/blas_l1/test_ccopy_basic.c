/* Individual test for ccopy_ (single complex copy) */
#include "../test_common.h"
#include <stdio.h>

extern void ccopy_(int *n, const float _Complex *cx, int *incx, float _Complex *cy, int *incy);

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

static void test_ccopy_basic(void) {
    TEST_SUITE("ccopy_ basic");

    {
        TEST_CASE("copy 2 complex values unit stride");
        int n = 2;
        int incx = 1;
        int incy = 1;
        float _Complex cx[2] = {1.0f + (2.0f * _Complex_I), 3.0f + (4.0f * _Complex_I)};
        float _Complex cy[2] = {0.0f + (0.0f * _Complex_I), 0.0f + (0.0f * _Complex_I)};

        ccopy_(&n, cx, &incx, cy, &incy);
        assert_complex_close_f(cy[0], cx[0], 1.0e-6f, "unit stride[0]");
        assert_complex_close_f(cy[1], cx[1], 1.0e-6f, "unit stride[1]");
    }

    {
        TEST_CASE("copy 1 complex value");
        int n = 1;
        int incx = 1;
        int incy = 1;
        float _Complex cx[1] = {-1.0f + (5.0f * _Complex_I)};
        float _Complex cy[1] = {0.0f + (0.0f * _Complex_I)};

        ccopy_(&n, cx, &incx, cy, &incy);
        assert_complex_close_f(cy[0], cx[0], 1.0e-6f, "single value");
    }

    {
        TEST_CASE("IEEE sentinels copy exactly");
        int n = 3;
        int incx = 1;
        int incy = 1;
        float _Complex cx[3] = {NAN - (0.0f * _Complex_I), INFINITY - (INFINITY * _Complex_I),
                                FLT_TRUE_MIN - (FLT_TRUE_MIN * _Complex_I)};
        float _Complex cy[3] = {1.0f + (0.0f * _Complex_I), 2.0f + (0.0f * _Complex_I), 3.0f + (0.0f * _Complex_I)};

        ccopy_(&n, cx, &incx, cy, &incy);
        ASSERT_TRUE(compare_complex_float_array_ieee(cy, cx, n, 0.0f), "ccopy IEEE copy");
    }

    {
        TEST_CASE("zero length quick return leaves destination unchanged");
        int n = 0;
        int incx = 1;
        int incy = 1;
        float _Complex cx[1] = {9.0f + (9.0f * _Complex_I)};
        float _Complex cy[2] = {NAN - (0.0f * _Complex_I), INFINITY - (INFINITY * _Complex_I)};

        ccopy_(&n, cx, &incx, cy, &incy);
        assert_complex_ieee_equal_f(cy[0], NAN - (0.0f * _Complex_I), 0.0f, "zero n[0]");
        assert_complex_ieee_equal_f(cy[1], INFINITY - (INFINITY * _Complex_I), 0.0f, "zero n[1]");
    }

    {
        TEST_CASE("negative strides copy reversed vectors correctly");
        int n = 2;
        int incx = -2;
        int incy = -2;
        float _Complex cx_storage[3] = {1.0f + (2.0f * _Complex_I), 20.0f + (0.0f * _Complex_I),
                                        -3.0f + (1.0f * _Complex_I)};
        float _Complex cy_storage[3] = {0.0f + (0.0f * _Complex_I), 30.0f + (0.0f * _Complex_I),
                                        0.0f + (0.0f * _Complex_I)};

        ccopy_(&n, cx_storage, &incx, cy_storage, &incy);
        assert_complex_close_f(cy_storage[2], cx_storage[2], 1.0e-6f, "neg stride first");
        assert_complex_close_f(cy_storage[0], cx_storage[0], 1.0e-6f, "neg stride second");
        assert_complex_close_f(cy_storage[1], 30.0f + (0.0f * _Complex_I), 1.0e-6f, "neg stride guard");
    }

    {
        TEST_CASE("offset windows copy only the embedded subset");
        int n = 2;
        int incx = 2;
        int incy = 2;
        float _Complex cx_storage[5] = {9.0f + (9.0f * _Complex_I), 1.0f + (0.5f * _Complex_I),
                                        -7.0f + (0.0f * _Complex_I), -2.0f + (3.0f * _Complex_I),
                                        6.0f - (1.0f * _Complex_I)};
        float _Complex cy_storage[5] = {8.0f + (8.0f * _Complex_I), 0.0f + (0.0f * _Complex_I),
                                        7.0f + (7.0f * _Complex_I), 0.0f + (0.0f * _Complex_I),
                                        -3.0f + (0.0f * _Complex_I)};

        ccopy_(&n, &cx_storage[1], &incx, &cy_storage[1], &incy);
        assert_complex_close_f(cy_storage[1], cx_storage[1], 1.0e-6f, "offset first");
        assert_complex_close_f(cy_storage[3], cx_storage[3], 1.0e-6f, "offset second");
        assert_complex_close_f(cy_storage[0], 8.0f + (8.0f * _Complex_I), 1.0e-6f, "offset guard before");
        assert_complex_close_f(cy_storage[2], 7.0f + (7.0f * _Complex_I), 1.0e-6f, "offset guard middle");
        assert_complex_close_f(cy_storage[4], -3.0f + (0.0f * _Complex_I), 1.0e-6f, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_ccopy_basic();
    print_test_summary("ccopy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
