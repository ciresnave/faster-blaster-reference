/* Test for dlacnv_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dlacnv_(int *n, double *v, double *w, double *cond);

static void test_dlacnv_basic(void) {
    TEST_SUITE("dlacnv_ basic");

    TEST_CASE("computes the ratio of Euclidean norms");
    {
        int n = 2;
        double v[2] = {3.0, 4.0};
        double w[2] = {6.0, 8.0};
        double cond = 0.0;

        dlacnv_(&n, v, w, &cond);
        ASSERT_EQ_DBL(cond, 2.0, 1.0e-12, "norm ratio");
    }

    TEST_CASE("zero norm input returns one");
    {
        int n = 2;
        double v[2] = {0.0, 0.0};
        double w[2] = {6.0, 8.0};
        double cond = 0.0;

        dlacnv_(&n, v, w, &cond);
        ASSERT_EQ_DBL(cond, 1.0, 0.0, "zero norm condition number");
    }
}

int main(void) {
    srand(42);
    test_dlacnv_basic();
    print_test_summary("dlacnv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
