/* Test for slaein_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slaein_(int *rightv, int *noinit, int *n, float *d, float *e, float *e2, int *m, float *w, float *z, int *ldz, float *b, float *bwk, int *info);

static void test_slaein_basic(void) {
    TEST_SUITE("slaein_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int rightv = 0;
    int noinit = 0;
    int n = 0;
    float d[1] = {0.0f};
    float e[1] = {0.0f};
    float e2[1] = {0.0f};
    int m = 0;
    float w[1] = {0.0f};
    float z[1] = {0.0f};
    int ldz = 1;
    float b[1] = {0.0f};
    float bwk[1] = {0.0f};
    int info = 0;
        slaein_(&rightv, &noinit, &n, d, e, e2, &m, w, z, &ldz, b, bwk, &info);
    ASSERT_TRUE(info == 0, "slaein_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slaein_basic();
    print_test_summary("slaein_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
