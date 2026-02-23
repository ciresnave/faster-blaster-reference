/* Test for dpttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpttrs_(const int *n, const int *nrhs, const double *d, const double *e, double *B, const int *ldb, int *info);

static void test_dpttrs_basic(void) {
    TEST_SUITE("dpttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int nrhs = 0;
    double d[1] = {0.0};
    double e[1] = {0.0};
    double B[1] = {0.0};
    int ldb = 1;
    int info = 0;
        dpttrs_(&n, &nrhs, d, e, B, &ldb, &info);
    ASSERT_TRUE(info == 0, "dpttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dpttrs_basic();
    print_test_summary("dpttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
