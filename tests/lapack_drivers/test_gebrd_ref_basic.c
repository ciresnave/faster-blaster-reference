/* Test for sgebrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgebrd_(int *m, int *n, float *a, int *lda, float *d, float *e, float *tauq, float *taup, float *work, int *lwork, int *info);

static void test_sgebrd_basic(void) {
    TEST_SUITE("sgebrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    float a[1] = {0};
    int lda = 1;
    float d[1] = {0};
    float e[1] = {0};
    float tauq[1] = {0};
    float taup[1] = {0};
    float work[1] = {0};
    int lwork = 1;
    int info = 0;

    sgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "sgebrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgebrd_basic();
    print_test_summary("sgebrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
