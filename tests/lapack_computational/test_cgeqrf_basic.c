/* Test for cgeqrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgeqrf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *lwork, int *info);

static void test_cgeqrf_basic(void) {
    TEST_SUITE("cgeqrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex tau[1] = {0.0f};
    float _Complex work[1] = {0.0f};
    int lwork = 1;
    int info = 0;
        cgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "cgeqrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgeqrf_basic();
    print_test_summary("cgeqrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
