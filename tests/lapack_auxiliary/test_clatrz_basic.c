/* Test for clatrz_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clatrz_(int *m, int *n, int *l, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work);

static void test_clatrz_basic(void) {
    TEST_SUITE("clatrz_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    int l = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex tau[1] = {0.0f};
    float _Complex work[1] = {0.0f};
        clatrz_(&m, &n, &l, a, &lda, tau, work);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "clatrz_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clatrz_basic();
    print_test_summary("clatrz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
