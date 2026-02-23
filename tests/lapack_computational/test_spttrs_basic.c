/* Test for spttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spttrs_(const int *n, const int *nrhs, const float *d, const float *e, float *B, const int *ldb, int *info);

static void test_spttrs_basic(void) {
    TEST_SUITE("spttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int nrhs = 0;
    float d[1] = {0.0f};
    float e[1] = {0.0f};
    float B[1] = {0.0f};
    int ldb = 1;
    int info = 0;
        spttrs_(&n, &nrhs, d, e, B, &ldb, &info);
    ASSERT_TRUE(info == 0, "spttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_spttrs_basic();
    print_test_summary("spttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
