/* Test for dlaein_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlaein_(int *rightv, int *noinit, int *n, double *d, double *e, double *e2, int *m, double *w, double *z, int *ldz, double *b, double *bwk, int *info);

static void test_dlaein_basic(void) {
    TEST_SUITE("dlaein_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int rightv = 0;
    int noinit = 0;
    int n = 0;
    double d[1] = {0.0};
    double e[1] = {0.0};
    double e2[1] = {0.0};
    int m = 0;
    double w[1] = {0.0};
    double z[1] = {0.0};
    int ldz = 1;
    double b[1] = {0.0};
    double bwk[1] = {0.0};
    int info = 0;
        dlaein_(&rightv, &noinit, &n, d, e, e2, &m, w, z, &ldz, b, bwk, &info);
    ASSERT_TRUE(info == 0, "dlaein_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlaein_basic();
    print_test_summary("dlaein_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
