/* Tests for zlacn2_ */
#include "../test_common.h"

extern void zlacn2_(int *n, double _Complex *v, double _Complex *x, double *est, int *kase, int *isave);

static double _Complex fb_test_zlacn2_make(double real_part, double imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void fb_apply_diag_za(int n, const double _Complex *diag, double _Complex *x) {
    for (int i = 0; i < n; ++i) {
        const double ar = creal(diag[i]);
        const double ai = cimag(diag[i]);
        const double xr = creal(x[i]);
        const double xi = cimag(x[i]);

        x[i] = fb_test_zlacn2_make((ar * xr) - (ai * xi), (ar * xi) + (ai * xr));
    }
}

static void fb_apply_diag_zah(int n, const double _Complex *diag, double _Complex *x) {
    for (int i = 0; i < n; ++i) {
        const double ar = creal(diag[i]);
        const double ai = cimag(diag[i]);
        const double xr = creal(x[i]);
        const double xi = cimag(x[i]);

        x[i] = fb_test_zlacn2_make((ar * xr) + (ai * xi), (ar * xi) - (ai * xr));
    }
}

static void test_zlacn2_basic(void) {
    TEST_SUITE("zlacn2_ basic");
    TEST_CASE("Quick returns for n equals zero");
    {
        int n = 0;
        double _Complex v[1] = {0.0};
        double _Complex x[1] = {0.0};
        double est = -1.0;
        int kase = 0;
        int isave[3] = {9, 9, 9};

        zlacn2_(&n, v, x, &est, &kase, isave);

        ASSERT_EQ_INT(kase, 0, "zlacn2 zero-n kase");
        ASSERT_EQ_DBL(est, 0.0, 0.0, "zlacn2 zero-n estimate");
    }

    TEST_CASE("Reverse communication estimates a diagonal complex matrix norm");
    {
        int n = 3;
        double _Complex diag[3] = {fb_test_zlacn2_make(1.0, 2.0), fb_test_zlacn2_make(0.0, -4.0),
                                   fb_test_zlacn2_make(-2.0, 0.0)};
        double _Complex v[3] = {0.0, 0.0, 0.0};
        double _Complex x[3] = {0.0, 0.0, 0.0};
        double est = 0.0;
        int kase = 0;
        int isave[3] = {0, 0, 0};

        zlacn2_(&n, v, x, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 1, "zlacn2 initial kase");
        ASSERT_EQ_DBL(creal(x[0]), 1.0 / 3.0, 1.0E-12, "zlacn2 initial x0");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0E-12, "zlacn2 initial x0 imag");

        fb_apply_diag_za(n, diag, x);
        zlacn2_(&n, v, x, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 2, "zlacn2 second kase");
        ASSERT_TRUE(est > 0.0, "zlacn2 intermediate estimate positive");

        fb_apply_diag_zah(n, diag, x);
        zlacn2_(&n, v, x, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 1, "zlacn2 third kase");
        ASSERT_EQ_DBL(creal(x[1]), 1.0, 0.0, "zlacn2 dominant basis index");
        ASSERT_EQ_DBL(creal(x[0]), 0.0, 0.0, "zlacn2 basis x0");
        ASSERT_EQ_DBL(creal(x[2]), 0.0, 0.0, "zlacn2 basis x2");

        fb_apply_diag_za(n, diag, x);
        zlacn2_(&n, v, x, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 0, "zlacn2 final kase");
        ASSERT_EQ_DBL(est, 4.0, 1.0E-12, "zlacn2 diagonal norm estimate");
    }
}

int main(void) {
    srand(42);
    test_zlacn2_basic();
    print_test_summary("zlacn2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
