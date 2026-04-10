/* Tests for dlacon_ */
#include "../test_common.h"

extern void dlacon_(int *n, double *v, double *x, double *est, int *kase);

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

    TEST_CASE("Initialization produces normalized iterate");
    {
        int n = 2;
        double v[2] = {0.0, 0.0};
        double x[2] = {0.0, 0.0};
        double est = -1.0;
        int kase = 0;

        dlacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(1, kase, "dlacon_ initial kase");
        ASSERT_EQ_DBL(est, 0.0, 1.0e-12, "dlacon_ initial est");
        ASSERT_EQ_DBL(x[0], 0.7071067811865475, 1.0e-12, "dlacon_ x0");
        ASSERT_EQ_DBL(x[1], 0.7071067811865475, 1.0e-12, "dlacon_ x1");
    }

    TEST_CASE("Iteration updates estimate and terminates");
    {
        int n = 2;
        double v[2] = {0.0, 0.0};
        double x[2] = {0.0, 0.0};
        double est = -1.0;
        int kase = 0;

        dlacon_(&n, v, x, &est, &kase);
        v[0] = 3.0;
        v[1] = 4.0;
        dlacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(2, kase, "dlacon_ second kase");
        ASSERT_EQ_DBL(est, 5.0, 1.0e-12, "dlacon_ second est");

        dlacon_(&n, v, x, &est, &kase);
        dlacon_(&n, v, x, &est, &kase);
        dlacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(0, kase, "dlacon_ final kase");
        ASSERT_EQ_DBL(est, 5.0, 1.0e-12, "dlacon_ final est");
    }
}

int main(void) {
    srand(42);
    test_dlacon_basic();
    print_test_summary("dlacon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
