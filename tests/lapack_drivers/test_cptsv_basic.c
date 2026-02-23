/* Test for cptsv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cptsv_(int *n, int *nrhs, float *d, float _Complex *e, float _Complex *b, int *ldb, int *info);

static void test_cptsv_basic(void) {
    TEST_SUITE("cptsv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int nrhs = 0;
    float d[1] = {0.0f};
    float _Complex e[1] = {0.0f};
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    int info = 0;
        cptsv_(&n, &nrhs, d, e, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "cptsv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cptsv_basic();
    print_test_summary("cptsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
