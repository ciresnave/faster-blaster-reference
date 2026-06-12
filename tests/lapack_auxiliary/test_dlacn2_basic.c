#include "../test_common.h"

extern void dlacn2_(int *n, double *v, double *x, int *isgn, double *est, int *kase, int *isave);

static void fb_apply_diag_da(int n, const double *diag, double *x) {
    for (int i = 0; i < n; ++i) {
        x[i] = diag[i] * x[i];
    }
}

static void test_dlacn2_basic(void) {
    TEST_SUITE("dlacn2_ basic");
    TEST_CASE("Quick returns for n equals zero");
    {
        int n = 0;
        double v[1] = {0.0};
        double x[1] = {0.0};
        int isgn[1] = {0};
        double est = -1.0;
        int kase = 0;
        int isave[3] = {9, 9, 9};

        dlacn2_(&n, v, x, isgn, &est, &kase, isave);

        ASSERT_EQ_INT(kase, 0, "dlacn2 zero-n kase");
        ASSERT_EQ_DBL(est, 0.0, 0.0, "dlacn2 zero-n estimate");
    }

    TEST_CASE("Reverse communication estimates a diagonal real matrix norm");
    {
        int n = 3;
        double diag[3] = {2.0, -3.0, 1.0};
        double v[3] = {0.0, 0.0, 0.0};
        double x[3] = {0.0, 0.0, 0.0};
        int isgn[3] = {0, 0, 0};
        double est = 0.0;
        int kase = 0;
        int isave[3] = {0, 0, 0};

        dlacn2_(&n, v, x, isgn, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 1, "dlacn2 initial kase");
        ASSERT_EQ_DBL(x[0], 1.0 / 3.0, 1.0E-12, "dlacn2 initial x0");

        fb_apply_diag_da(n, diag, x);
        dlacn2_(&n, v, x, isgn, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 2, "dlacn2 second kase");
        ASSERT_EQ_DBL(est, 2.0, 1.0E-12, "dlacn2 intermediate estimate");
        ASSERT_EQ_INT(isgn[0], 1, "dlacn2 first sign");
        ASSERT_EQ_INT(isgn[1], -1, "dlacn2 second sign");
        ASSERT_EQ_INT(isgn[2], 1, "dlacn2 third sign");

        fb_apply_diag_da(n, diag, x);
        dlacn2_(&n, v, x, isgn, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 1, "dlacn2 third kase");
        ASSERT_EQ_DBL(x[1], 1.0, 0.0, "dlacn2 dominant basis index");
        ASSERT_EQ_DBL(x[0], 0.0, 0.0, "dlacn2 basis x0");
        ASSERT_EQ_DBL(x[2], 0.0, 0.0, "dlacn2 basis x2");

        fb_apply_diag_da(n, diag, x);
        dlacn2_(&n, v, x, isgn, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 0, "dlacn2 final kase");
        ASSERT_EQ_DBL(est, 3.0, 1.0E-12, "dlacn2 diagonal norm estimate");
    }
}

int main(void) {
    srand(42);
    test_dlacn2_basic();
    print_test_summary("dlacn2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}