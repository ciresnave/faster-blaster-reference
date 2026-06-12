/* Tests for zlacon_ */
#include "../test_common.h"

extern void zlacon_(int *n, double _Complex *v, double _Complex *x, double *est, int *kase);

static double _Complex fb_test_zlacon_make(double real_part, double imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void fb_apply_diag_za(int n, const double _Complex *diag, double _Complex *x) {
    for (int i = 0; i < n; ++i) {
        const double ar = creal(diag[i]);
        const double ai = cimag(diag[i]);
        const double xr = creal(x[i]);
        const double xi = cimag(x[i]);

        x[i] = fb_test_zlacon_make((ar * xr) - (ai * xi), (ar * xi) + (ai * xr));
    }
}

static void fb_apply_diag_zah(int n, const double _Complex *diag, double _Complex *x) {
    for (int i = 0; i < n; ++i) {
        const double ar = creal(diag[i]);
        const double ai = cimag(diag[i]);
        const double xr = creal(x[i]);
        const double xi = cimag(x[i]);

        x[i] = fb_test_zlacon_make((ar * xr) + (ai * xi), (ar * xi) - (ai * xr));
    }
}

static void test_zlacon_basic(void) {
    TEST_SUITE("zlacon_ basic");

    TEST_CASE("Quick return for n=0");
    {
        int n = 0;
        double est = -1.0;
        int kase = 0;

        zlacon_(&n, NULL, NULL, &est, &kase);

        ASSERT_EQ_INT(0, kase, "zlacon_ quick return kase");
        ASSERT_EQ_DBL(est, 0.0, 1.0e-12, "zlacon_ quick return est");
    }

    TEST_CASE("Initialization produces a uniform iterate");
    {
        int n = 3;
        double _Complex v[3] = {0.0, 0.0, 0.0};
        double _Complex x[3] = {0.0, 0.0, 0.0};
        double est = -1.0;
        int kase = 0;

        zlacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(1, kase, "zlacon_ initial kase");
        ASSERT_EQ_DBL(est, 0.0, 1.0e-12, "zlacon_ initial est");
        ASSERT_EQ_DBL(creal(x[0]), 1.0 / 3.0, 1.0e-12, "zlacon_ x0 real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zlacon_ x0 imag");
        ASSERT_EQ_DBL(creal(x[1]), 1.0 / 3.0, 1.0e-12, "zlacon_ x1 real");
        ASSERT_EQ_DBL(cimag(x[1]), 0.0, 1.0e-12, "zlacon_ x1 imag");
        ASSERT_EQ_DBL(creal(x[2]), 1.0 / 3.0, 1.0e-12, "zlacon_ x2 real");
        ASSERT_EQ_DBL(cimag(x[2]), 0.0, 1.0e-12, "zlacon_ x2 imag");
    }

    TEST_CASE("Reverse communication estimates a diagonal complex matrix norm");
    {
        int n = 3;
        const double inv_sqrt5 = 0.44721359549995794;
        double _Complex diag[3] = {fb_test_zlacon_make(1.0, 2.0), fb_test_zlacon_make(0.0, -4.0),
                                   fb_test_zlacon_make(-2.0, 0.0)};
        double _Complex v[3] = {0.0, 0.0, 0.0};
        double _Complex x[3] = {0.0, 0.0, 0.0};
        double est = 0.0;
        int kase = 0;

        zlacon_(&n, v, x, &est, &kase);
        fb_apply_diag_za(n, diag, x);
        zlacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(2, kase, "zlacon_ second kase");
        ASSERT_EQ_DBL(est, (4.0 / 3.0) + (sqrt(5.0) / 3.0) + (2.0 / 3.0), 1.0e-12, "zlacon_ second est");
        ASSERT_EQ_DBL(creal(x[0]), inv_sqrt5, 1.0e-12, "zlacon_ sign x0 real");
        ASSERT_EQ_DBL(cimag(x[0]), 2.0 * inv_sqrt5, 1.0e-12, "zlacon_ sign x0 imag");
        ASSERT_EQ_DBL(creal(x[1]), 0.0, 1.0e-12, "zlacon_ sign x1 real");
        ASSERT_EQ_DBL(cimag(x[1]), -1.0, 1.0e-12, "zlacon_ sign x1 imag");
        ASSERT_EQ_DBL(creal(x[2]), -1.0, 1.0e-12, "zlacon_ sign x2 real");
        ASSERT_EQ_DBL(cimag(x[2]), 0.0, 1.0e-12, "zlacon_ sign x2 imag");

        fb_apply_diag_zah(n, diag, x);
        zlacon_(&n, v, x, &est, &kase);
        ASSERT_EQ_INT(1, kase, "zlacon_ third kase");
        ASSERT_EQ_DBL(creal(x[0]), 0.0, 0.0, "zlacon_ basis x0 real");
        ASSERT_EQ_DBL(creal(x[1]), 1.0, 0.0, "zlacon_ basis x1 real");
        ASSERT_EQ_DBL(creal(x[2]), 0.0, 0.0, "zlacon_ basis x2 real");

        fb_apply_diag_za(n, diag, x);
        zlacon_(&n, v, x, &est, &kase);
        ASSERT_EQ_INT(0, kase, "zlacon_ final kase");
        ASSERT_EQ_DBL(est, 4.0, 1.0e-12, "zlacon_ final est");
    }
}

int main(void) {
    srand(42);
    test_zlacon_basic();
    print_test_summary("zlacon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
