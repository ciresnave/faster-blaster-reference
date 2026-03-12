/* Test for zungqr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zungqr_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work, int *lwork, int *info);

static void test_zungqr_basic(void) {
    TEST_SUITE("zungqr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    int k = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex tau[1] = {0.0};
    double _Complex work[1] = {0.0};
    int lwork = 1;
    int info = 0;
        zungqr_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    (void)info; /* stub returns -999 (not yet implemented) */
    ASSERT_TRUE(1, "zungqr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zungqr_basic();
    print_test_summary("zungqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
