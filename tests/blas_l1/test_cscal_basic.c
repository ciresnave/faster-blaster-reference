/* Individual test for cscal_ (single complex scale by complex scalar) */
#include "../test_common.h"
#include <stdio.h>

extern void cscal_(int *n, const float _Complex *ca, float _Complex *cx, int *incx);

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

static void test_cscal_basic(void) {
    TEST_SUITE("cscal_ basic");

    {
        TEST_CASE("scale [(1+0i),(0+1i)] by (2+0i)");
        int n = 2;
        int incx = 1;
        float _Complex ca = 2.0f + (0.0f * _Complex_I);
        float _Complex cx[2] = {1.0f + (0.0f * _Complex_I), 0.0f + (1.0f * _Complex_I)};

        cscal_(&n, &ca, cx, &incx);
        assert_complex_close_f(cx[0], 2.0f + (0.0f * _Complex_I), 1.0e-6f, "unit stride[0]");
        assert_complex_close_f(cx[1], 0.0f + (2.0f * _Complex_I), 1.0e-6f, "unit stride[1]");
    }

    {
        TEST_CASE("scale [(1+1i)] by (1+1i) = (0+2i)");
        int n = 1;
        int incx = 1;
        float _Complex ca = 1.0f + (1.0f * _Complex_I);
        float _Complex cx[1] = {1.0f + (1.0f * _Complex_I)};

        cscal_(&n, &ca, cx, &incx);
        assert_complex_close_f(cx[0], 0.0f + (2.0f * _Complex_I), 1.0e-6f, "single value");
    }

    {
        TEST_CASE("special IEEE values propagate predictably");
        int n = 3;
        int incx = 1;
        float _Complex ca = 1.0f + (0.0f * _Complex_I);
        float _Complex cx[3] = {NAN + (1.0f * _Complex_I), 2.0f + (NAN * _Complex_I),
                                FLT_TRUE_MIN - (FLT_TRUE_MIN * _Complex_I)};
        float _Complex expected[3] = {NAN + (NAN * _Complex_I), NAN + (NAN * _Complex_I),
                                      FLT_TRUE_MIN - (FLT_TRUE_MIN * _Complex_I)};

        cscal_(&n, &ca, cx, &incx);
        ASSERT_TRUE(compare_complex_float_array_ieee(cx, expected, 3, 0.0f), "cscal IEEE propagation");
    }

    {
        TEST_CASE("zero length quick return leaves vector unchanged");
        int n = 0;
        int incx = 1;
        float _Complex ca = 3.0f + (2.0f * _Complex_I);
        float _Complex cx[2] = {NAN - (0.0f * _Complex_I), INFINITY - (INFINITY * _Complex_I)};

        cscal_(&n, &ca, cx, &incx);
        assert_complex_ieee_equal_f(cx[0], NAN - (0.0f * _Complex_I), 0.0f, "zero n[0]");
        assert_complex_ieee_equal_f(cx[1], INFINITY - (INFINITY * _Complex_I), 0.0f, "zero n[1]");
    }

    {
        TEST_CASE("negative strides scale reversed vectors correctly");
        int n = 2;
        int incx = -2;
        float _Complex ca = 1.0f - (0.5f * _Complex_I);
        float _Complex cx_storage[3] = {1.0f + (1.0f * _Complex_I), 20.0f + (0.0f * _Complex_I),
                                        2.0f - (1.0f * _Complex_I)};

        cscal_(&n, &ca, cx_storage, &incx);
        assert_complex_close_f(cx_storage[2], 1.5f - (2.0f * _Complex_I), 1.0e-6f, "neg stride first");
        assert_complex_close_f(cx_storage[0], 1.5f + (0.5f * _Complex_I), 1.0e-6f, "neg stride second");
        assert_complex_close_f(cx_storage[1], 20.0f + (0.0f * _Complex_I), 1.0e-6f, "neg stride guard");
    }

    {
        TEST_CASE("offset windows scale only the embedded subset");
        int n = 2;
        int incx = 2;
        float _Complex ca = -0.5f + (1.0f * _Complex_I);
        float _Complex cx_storage[5] = {9.0f + (9.0f * _Complex_I), 1.0f + (0.5f * _Complex_I),
                                        -7.0f + (0.0f * _Complex_I), -2.0f + (3.0f * _Complex_I),
                                        6.0f - (1.0f * _Complex_I)};

        cscal_(&n, &ca, &cx_storage[1], &incx);
        assert_complex_close_f(cx_storage[1], -1.0f + (0.75f * _Complex_I), 1.0e-6f, "offset first");
        assert_complex_close_f(cx_storage[3], -2.0f - (3.5f * _Complex_I), 1.0e-6f, "offset second");
        assert_complex_close_f(cx_storage[0], 9.0f + (9.0f * _Complex_I), 1.0e-6f, "offset guard before");
        assert_complex_close_f(cx_storage[2], -7.0f + (0.0f * _Complex_I), 1.0e-6f, "offset guard middle");
        assert_complex_close_f(cx_storage[4], 6.0f - (1.0f * _Complex_I), 1.0e-6f, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_cscal_basic();
    print_test_summary("cscal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
