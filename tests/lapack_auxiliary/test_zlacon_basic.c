/* Tests for zlacon_ */
#include "../test_common.h"

extern void zlacon_(int *n, double *v, double *x, double *est, int *kase);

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

    TEST_CASE("Initialization produces uniform iterate");
    {
        int n = 2;
        double v[4] = {0.0, 0.0, 0.0, 0.0};
        double x[4] = {0.0, 0.0, 0.0, 0.0};
        double est = -1.0;
        int kase = 0;

        zlacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(1, kase, "zlacon_ initial kase");
        ASSERT_EQ_DBL(est, 0.0, 1.0e-12, "zlacon_ initial est");
        ASSERT_EQ_DBL(x[0], 0.5, 1.0e-12, "zlacon_ x0 real");
        ASSERT_EQ_DBL(x[1], 0.0, 1.0e-12, "zlacon_ x0 imag");
        ASSERT_EQ_DBL(x[2], 0.5, 1.0e-12, "zlacon_ x1 real");
        ASSERT_EQ_DBL(x[3], 0.0, 1.0e-12, "zlacon_ x1 imag");
    }

    TEST_CASE("Iteration updates estimate, sign, and terminates");
    {
        int n = 2;
        double v[4] = {0.0, 0.0, 0.0, 0.0};
        double x[4] = {0.0, 0.0, 0.0, 0.0};
        double est = -1.0;
        int kase = 0;

        zlacon_(&n, v, x, &est, &kase);
        v[0] = 3.0;
        v[1] = 4.0;
        zlacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(2, kase, "zlacon_ second kase");
        ASSERT_EQ_DBL(est, 5.0, 1.0e-12, "zlacon_ second est");
        ASSERT_EQ_DBL(x[0], 0.6, 1.0e-12, "zlacon_ sign x0 real");
        ASSERT_EQ_DBL(x[1], 0.8, 1.0e-12, "zlacon_ sign x0 imag");
        ASSERT_EQ_DBL(x[2], 1.0, 1.0e-12, "zlacon_ sign x1 real");
        ASSERT_EQ_DBL(x[3], 0.0, 1.0e-12, "zlacon_ sign x1 imag");

        zlacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(0, kase, "zlacon_ final kase");
        ASSERT_EQ_DBL(est, 5.0, 1.0e-12, "zlacon_ final est");
    }
}

int main(void) {
    srand(42);
    test_zlacon_basic();
    print_test_summary("zlacon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
