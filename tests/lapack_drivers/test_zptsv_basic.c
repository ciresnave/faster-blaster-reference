/* Test for zptsv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zptsv_(int *n, int *nrhs, double *d, double _Complex *e, double _Complex *b, int *ldb, int *info);

static void test_zptsv_basic(void) {
    TEST_SUITE("zptsv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int nrhs = 0;
    double d[1] = {0.0};
    double _Complex e[1] = {0.0};
    double _Complex b[1] = {0.0};
    int ldb = 1;
    int info = 0;
        zptsv_(&n, &nrhs, d, e, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "zptsv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zptsv_basic();
    print_test_summary("zptsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
