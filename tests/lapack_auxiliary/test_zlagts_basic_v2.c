/* Deterministic subset coverage for zlagts_ */
#include "../test_common.h"

extern void zlagts_(int *job, int *n, double _Complex *a, double _Complex *b, double _Complex *c, double _Complex *d,
                    int *in, double _Complex *y, double _Complex *tol, int *info);

static void test_zlagts_basic_v2(void) {
    TEST_SUITE("zlagts_ basic v2");

    TEST_CASE("Subset no-pivot solve preserves trailing complex guards");
    {
        int job = 1;
        int n = 3;
        double _Complex a[5] = {__builtin_complex(2.0, 0.0), __builtin_complex(3.0, 0.0), __builtin_complex(4.0, 0.0),
                                __builtin_complex(55.0, 550.0), __builtin_complex(56.0, 560.0)};
        double _Complex b[4] = {__builtin_complex(1.0, 0.0), __builtin_complex(-2.0, 0.0),
                                __builtin_complex(57.0, 570.0), __builtin_complex(58.0, 580.0)};
        double _Complex c[4] = {__builtin_complex(0.25, 0.0), __builtin_complex(-0.5, 0.0),
                                __builtin_complex(59.0, 590.0), __builtin_complex(60.0, 600.0)};
        double _Complex d[3] = {__builtin_complex(0.5, 0.0), __builtin_complex(61.0, 610.0),
                                __builtin_complex(62.0, 620.0)};
        int in[5] = {0, 0, 0, 99, 98};
        double _Complex y[5] = {__builtin_complex(1.25, 4.75), __builtin_complex(-3.6875, 5.1875),
                                __builtin_complex(4.0, -4.0), __builtin_complex(77.0, 770.0),
                                __builtin_complex(78.0, 780.0)};
        double _Complex tol = __builtin_complex(0.0, 0.0);
        int info = -1;

        zlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "zlagts subset no-pivot info");
        ASSERT_EQ_DBL(creal(y[0]), 1.0, 1.0e-12, "zlagts subset no-pivot x0 real");
        ASSERT_EQ_DBL(cimag(y[0]), 2.0, 1.0e-12, "zlagts subset no-pivot x0 imag");
        ASSERT_EQ_DBL(creal(y[1]), -1.0, 1.0e-12, "zlagts subset no-pivot x1 real");
        ASSERT_EQ_DBL(cimag(y[1]), 1.0, 1.0e-12, "zlagts subset no-pivot x1 imag");
        ASSERT_EQ_DBL(creal(y[2]), 0.5, 1.0e-12, "zlagts subset no-pivot x2 real");
        ASSERT_EQ_DBL(cimag(y[2]), -0.5, 1.0e-12, "zlagts subset no-pivot x2 imag");
        ASSERT_EQ_DBL(creal(y[3]), 77.0, 1.0e-12, "zlagts subset no-pivot guard real");
        ASSERT_EQ_DBL(cimag(y[3]), 770.0, 1.0e-12, "zlagts subset no-pivot guard imag");
    }

    TEST_CASE("Subset transpose solve preserves trailing complex guards");
    {
        int job = 2;
        int n = 3;
        double _Complex a[5] = {__builtin_complex(2.0, 0.0), __builtin_complex(3.0, 0.0), __builtin_complex(4.0, 0.0),
                                __builtin_complex(55.0, 550.0), __builtin_complex(56.0, 560.0)};
        double _Complex b[4] = {__builtin_complex(1.0, 0.0), __builtin_complex(-2.0, 0.0),
                                __builtin_complex(57.0, 570.0), __builtin_complex(58.0, 580.0)};
        double _Complex c[4] = {__builtin_complex(0.25, 0.0), __builtin_complex(-0.5, 0.0),
                                __builtin_complex(59.0, 590.0), __builtin_complex(60.0, 600.0)};
        double _Complex d[3] = {__builtin_complex(0.5, 0.0), __builtin_complex(61.0, 610.0),
                                __builtin_complex(62.0, 620.0)};
        int in[5] = {0, 0, 0, 99, 98};
        double _Complex y[5] = {__builtin_complex(3.0, -1.75), __builtin_complex(9.0, -3.875),
                                __builtin_complex(-8.25, 13.5625), __builtin_complex(77.0, 770.0),
                                __builtin_complex(78.0, 780.0)};
        double _Complex tol = __builtin_complex(0.0, 0.0);
        int info = -1;

        zlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "zlagts subset transpose info");
        ASSERT_EQ_DBL(creal(y[0]), 1.0, 1.0e-12, "zlagts subset transpose x0 real");
        ASSERT_EQ_DBL(cimag(y[0]), -1.0, 1.0e-12, "zlagts subset transpose x0 imag");
        ASSERT_EQ_DBL(creal(y[1]), 2.0, 1.0e-12, "zlagts subset transpose x1 real");
        ASSERT_EQ_DBL(cimag(y[1]), 0.5, 1.0e-12, "zlagts subset transpose x1 imag");
        ASSERT_EQ_DBL(creal(y[2]), -1.0, 1.0e-12, "zlagts subset transpose x2 real");
        ASSERT_EQ_DBL(cimag(y[2]), 3.0, 1.0e-12, "zlagts subset transpose x2 imag");
        ASSERT_EQ_DBL(creal(y[4]), 78.0, 1.0e-12, "zlagts subset transpose guard real");
        ASSERT_EQ_DBL(cimag(y[4]), 780.0, 1.0e-12, "zlagts subset transpose guard imag");
    }

    TEST_CASE("Subset pivot solve uses only the active complex block");
    {
        int job = 1;
        int n = 2;
        double _Complex a[4] = {__builtin_complex(2.0, 0.0), __builtin_complex(4.0, 0.0),
                                __builtin_complex(55.0, 550.0), __builtin_complex(56.0, 560.0)};
        double _Complex b[3] = {__builtin_complex(3.0, 0.0), __builtin_complex(57.0, 570.0),
                                __builtin_complex(58.0, 580.0)};
        double _Complex c[3] = {__builtin_complex(0.5, 0.0), __builtin_complex(59.0, 590.0),
                                __builtin_complex(60.0, 600.0)};
        double _Complex d[2] = {__builtin_complex(0.0, 0.0), __builtin_complex(61.0, 610.0)};
        int in[4] = {1, 0, 99, 98};
        double _Complex y[4] = {__builtin_complex(-4.5, 4.75), __builtin_complex(-1.0, 5.5),
                                __builtin_complex(77.0, 770.0), __builtin_complex(78.0, 780.0)};
        double _Complex tol = __builtin_complex(0.0, 0.0);
        int info = -1;

        zlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "zlagts subset pivot info");
        ASSERT_EQ_DBL(creal(y[0]), 1.0, 1.0e-12, "zlagts subset pivot x0 real");
        ASSERT_EQ_DBL(cimag(y[0]), 2.0, 1.0e-12, "zlagts subset pivot x0 imag");
        ASSERT_EQ_DBL(creal(y[1]), -1.0, 1.0e-12, "zlagts subset pivot x1 real");
        ASSERT_EQ_DBL(cimag(y[1]), 0.5, 1.0e-12, "zlagts subset pivot x1 imag");
        ASSERT_EQ_DBL(creal(y[2]), 77.0, 1.0e-12, "zlagts subset pivot guard real");
        ASSERT_EQ_DBL(cimag(y[2]), 770.0, 1.0e-12, "zlagts subset pivot guard imag");
    }

    TEST_CASE("Subset negative job perturbs only the active complex diagonal");
    {
        int job = -1;
        int n = 1;
        double _Complex a[3] = {__builtin_complex(0.0, 0.0), __builtin_complex(55.0, 550.0), __builtin_complex(56.0, 560.0)};
        double _Complex b[2] = {__builtin_complex(0.0, 0.0), __builtin_complex(57.0, 570.0)};
        double _Complex c[2] = {__builtin_complex(0.0, 0.0), __builtin_complex(58.0, 580.0)};
        double _Complex d[2] = {__builtin_complex(0.0, 0.0), __builtin_complex(59.0, 590.0)};
        int in[3] = {0, 99, 98};
        double _Complex y[3] = {__builtin_complex(2.0, -4.0), __builtin_complex(77.0, 770.0),
                                __builtin_complex(78.0, 780.0)};
        double _Complex tol = __builtin_complex(0.0, 0.0);
        int info = -1;

        zlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "zlagts subset perturb info");
        ASSERT_TRUE(creal(tol) > 0.0, "zlagts subset perturb updates tol");
        ASSERT_EQ_DBL(cimag(tol), 0.0, 1.0e-18, "zlagts subset perturb tol imag");
        ASSERT_EQ_DBL(creal(y[0]), 2.0 / creal(tol), 32.0, "zlagts subset perturb real");
        ASSERT_EQ_DBL(cimag(y[0]), -4.0 / creal(tol), 32.0, "zlagts subset perturb imag");
        ASSERT_EQ_DBL(creal(y[1]), 77.0, 1.0e-12, "zlagts subset perturb guard real");
        ASSERT_EQ_DBL(cimag(y[1]), 770.0, 1.0e-12, "zlagts subset perturb guard imag");
    }
}

int main(void) {
    srand(42);
    test_zlagts_basic_v2();
    print_test_summary("zlagts_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
