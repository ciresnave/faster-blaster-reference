/* Test for sptsv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sptsv_(int *n, int *nrhs, float *d, float *e, float *b, int *ldb, int *info);

static void test_sptsv_basic(void) {
    TEST_SUITE("sptsv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int nrhs = 0;
    float d[1] = {0};
    float e[1] = {0};
    float b[1] = {0};
    int ldb = 1;
    int info = 0;

    sptsv_(&n, &nrhs, d, e, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "sptsv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sptsv_basic();
    print_test_summary("sptsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
