/* Test for sgeqrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgeqrf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);

static void test_sgeqrf_basic(void) {
    TEST_SUITE("sgeqrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    float a[1] = {0.0f};
    int lda = 1;
    float tau[1] = {0.0f};
    float work[1] = {0.0f};
    int lwork = 1;
    int info = 0;
        sgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "sgeqrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgeqrf_basic();
    print_test_summary("sgeqrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
