/* Test for zlay2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zlay2_(double _Complex *a, double _Complex *b, double _Complex *c, double _Complex *rt1, double _Complex *rt2);

static double _Complex zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void assert_zc_close(double _Complex actual, double _Complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(__real__(actual), __real__(expected), tol, real_label);
    ASSERT_EQ_DBL(__imag__(actual), __imag__(expected), tol, imag_label);
}

static void test_zlay2_basic(void) {
    TEST_SUITE("zlay2_ basic");
    TEST_CASE("computes exact complex roots for a non-trivial symmetric matrix");
    {
        double _Complex a = zc(2.0, 0.0);
        double _Complex b = zc(0.0, 1.0);
        double _Complex c = zc(2.0, 0.0);
        double _Complex rt1 = zc(0.0, 0.0);
        double _Complex rt2 = zc(0.0, 0.0);

        zlay2_(&a, &b, &c, &rt1, &rt2);
        assert_zc_close(rt1, zc(2.0, 1.0), 1e-12, "non-trivial rt1");
        assert_zc_close(rt2, zc(2.0, -1.0), 1e-12, "non-trivial rt2");
    }

    TEST_CASE("zero off-diagonal returns a repeated complex root");
    {
        double _Complex a = zc(1.5, -0.5);
        double _Complex b = zc(0.0, 0.0);
        double _Complex c = zc(1.5, -0.5);
        double _Complex rt1 = zc(0.0, 0.0);
        double _Complex rt2 = zc(0.0, 0.0);

        zlay2_(&a, &b, &c, &rt1, &rt2);
        assert_zc_close(rt1, zc(1.5, -0.5), 1e-12, "repeated root rt1");
        assert_zc_close(rt2, zc(1.5, -0.5), 1e-12, "repeated root rt2");
    }
}

int main(void) {
    srand(42);
    test_zlay2_basic();
    print_test_summary("zlay2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
