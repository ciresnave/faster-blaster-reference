/* Test for zgeqrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgeqrf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *lwork, int *info);

static void test_zgeqrf_basic(void) {
    TEST_SUITE("zgeqrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex tau[1] = {0.0};
    double _Complex work[1] = {0.0};
    int lwork = 1;
    int info = 0;
        zgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "zgeqrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgeqrf_basic();
    print_test_summary("zgeqrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
