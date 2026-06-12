/* Tests for dlacon_ */
#include "../test_common.h"

extern void dlacon_(int *n, double *v, double *x, double *est, int *kase);

static void fb_apply_diag_da(int n, const double *diag, double *x) {
    for (int i = 0; i < n; ++i) {
        x[i] = diag[i] * x[i];
    }
}

static void test_dlacon_basic(void) {
    TEST_SUITE("dlacon_ basic");

    TEST_CASE("Quick return for n=0");
    {
        int n = 0;
        double est = -1.0;
        int kase = 0;

        dlacon_(&n, NULL, NULL, &est, &kase);

        ASSERT_EQ_INT(0, kase, "dlacon_ quick return kase");
        ASSERT_EQ_DBL(est, 0.0, 1.0e-12, "dlacon_ quick return est");
    }

    TEST_CASE("Initialization produces a uniform iterate");
    {
        int n = 3;
        double v[3] = {0.0, 0.0, 0.0};
        double x[3] = {0.0, 0.0, 0.0};
        double est = -1.0;
        int kase = 0;

        dlacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(1, kase, "dlacon_ initial kase");
        ASSERT_EQ_DBL(est, 0.0, 1.0e-12, "dlacon_ initial est");
        ASSERT_EQ_DBL(x[0], 1.0 / 3.0, 1.0e-12, "dlacon_ x0");
        ASSERT_EQ_DBL(x[1], 1.0 / 3.0, 1.0e-12, "dlacon_ x1");
        ASSERT_EQ_DBL(x[2], 1.0 / 3.0, 1.0e-12, "dlacon_ x2");
    }

    TEST_CASE("Reverse communication estimates a diagonal real matrix norm");
    {
        int n = 3;
        double diag[3] = {2.0, -3.0, 1.0};
        double v[3] = {0.0, 0.0, 0.0};
        double x[3] = {0.0, 0.0, 0.0};
        double est = 0.0;
        int kase = 0;

        dlacon_(&n, v, x, &est, &kase);
        fb_apply_diag_da(n, diag, x);
        dlacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(2, kase, "dlacon_ second kase");
        ASSERT_EQ_DBL(est, 2.0, 1.0e-12, "dlacon_ second est");
        ASSERT_EQ_DBL(x[0], 1.0, 0.0, "dlacon_ sign x0");
        ASSERT_EQ_DBL(x[1], -1.0, 0.0, "dlacon_ sign x1");
        ASSERT_EQ_DBL(x[2], 1.0, 0.0, "dlacon_ sign x2");

        fb_apply_diag_da(n, diag, x);
        dlacon_(&n, v, x, &est, &kase);
        ASSERT_EQ_INT(1, kase, "dlacon_ third kase");
        ASSERT_EQ_DBL(x[0], 0.0, 0.0, "dlacon_ basis x0");
        ASSERT_EQ_DBL(x[1], 1.0, 0.0, "dlacon_ basis x1");
        ASSERT_EQ_DBL(x[2], 0.0, 0.0, "dlacon_ basis x2");

        fb_apply_diag_da(n, diag, x);
        dlacon_(&n, v, x, &est, &kase);
        ASSERT_EQ_INT(0, kase, "dlacon_ final kase");
        ASSERT_EQ_DBL(est, 3.0, 1.0e-12, "dlacon_ final est");
    }
}

int main(void) {
    srand(42);
    test_dlacon_basic();
    print_test_summary("dlacon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
