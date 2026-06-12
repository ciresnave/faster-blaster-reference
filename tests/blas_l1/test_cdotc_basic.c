/* Individual test for cdotc_ (single complex dot conjugate) */
#include "../test_common.h"
#include <stdio.h>

extern float _Complex cdotc_(int *n, const float _Complex *cx, int *incx, const float _Complex *cy, int *incy);

static void assert_complex_close_f(float _Complex actual, float _Complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void test_cdotc_basic(void) {
    TEST_SUITE("cdotc_ basic");

    {
        TEST_CASE("cdotc: conj(1+0i)*(2+3i) = 1*(2+3i) = 2+3i");
        int n = 1, incx = 1, incy = 1;
        float _Complex cx[1] = {1.0f + 0.0f * _Complex_I};
        float _Complex cy[1] = {2.0f + 3.0f * _Complex_I};
        float _Complex result = cdotc_(&n, cx, &incx, cy, &incy);
        float _Complex expected = 2.0f + 3.0f * _Complex_I;
        assert_complex_close_f(result, expected, 1.0e-6f, "single term");
    }

    {
        TEST_CASE("cdotc: conj(0+1i)*(0+1i) = (0-1i)*(0+1i) = 1+0i");
        int n = 1, incx = 1, incy = 1;
        float _Complex cx[1] = {0.0f + 1.0f * _Complex_I};
        float _Complex cy[1] = {0.0f + 1.0f * _Complex_I};
        float _Complex result = cdotc_(&n, cx, &incx, cy, &incy);
        float _Complex expected = 1.0f + 0.0f * _Complex_I;
        assert_complex_close_f(result, expected, 1.0e-6f, "pure imaginary");
    }

    {
        TEST_CASE("cdotc: zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        int incy = 1;
        float _Complex cx[1] = {NAN - (INFINITY * _Complex_I)};
        float _Complex cy[1] = {INFINITY + (NAN * _Complex_I)};
        float _Complex result = cdotc_(&n, cx, &incx, cy, &incy);

        assert_complex_close_f(result, 0.0f + 0.0f * _Complex_I, 1.0e-6f, "zero length");
    }

    {
        TEST_CASE("cdotc: negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        int incy = -2;
        float _Complex cx_storage[3] = {1.0f + 2.0f * _Complex_I, 20.0f + 0.0f * _Complex_I, 2.0f - 1.0f * _Complex_I};
        float _Complex cy_storage[3] = {4.0f - 1.0f * _Complex_I, 30.0f + 0.0f * _Complex_I, -1.0f + 3.0f * _Complex_I};
        float _Complex result = cdotc_(&n, cx_storage, &incx, cy_storage, &incy);

        assert_complex_close_f(result, -3.0f - 4.0f * _Complex_I, 1.0e-6f, "negative stride");
    }

    {
        TEST_CASE("cdotc: offset windows accumulate only the embedded subset");
        int n = 2;
        int incx = 2;
        int incy = 2;
        float _Complex cx_storage[5] = {9.0f + 0.0f * _Complex_I, 1.0f + 2.0f * _Complex_I, -7.0f + 0.0f * _Complex_I,
                                        -2.0f + 1.0f * _Complex_I, 6.0f + 0.0f * _Complex_I};
        float _Complex cy_storage[5] = {8.0f + 0.0f * _Complex_I, 3.0f - 1.0f * _Complex_I, 7.0f + 0.0f * _Complex_I,
                                        0.5f + 4.0f * _Complex_I, -3.0f + 0.0f * _Complex_I};
        float _Complex result = cdotc_(&n, &cx_storage[1], &incx, &cy_storage[1], &incy);

        assert_complex_close_f(result, 4.0f - 15.5f * _Complex_I, 1.0e-6f, "offset subset");
    }
}

int main(void) {
    srand(42);
    test_cdotc_basic();
    print_test_summary("cdotc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
