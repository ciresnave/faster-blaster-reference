/* Test for zlatrz_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlatrz_(int *m, int *n, int *l, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work);

static void test_zlatrz_basic(void) {
    TEST_SUITE("zlatrz_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    int l = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex tau[1] = {0.0};
    double _Complex work[1] = {0.0};
        zlatrz_(&m, &n, &l, a, &lda, tau, work);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlatrz_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlatrz_basic();
    print_test_summary("zlatrz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
