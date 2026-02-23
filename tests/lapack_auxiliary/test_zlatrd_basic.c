/* Test for zlatrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlatrd_(char *uplo, int *n, int *nb, double _Complex *a, int *lda, double _Complex *e, double _Complex *tau, double _Complex *w, int *ldw);

static void test_zlatrd_basic(void) {
    TEST_SUITE("zlatrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nb = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex e[1] = {0.0};
    double _Complex tau[1] = {0.0};
    double _Complex w[1] = {0.0};
    int ldw = 0;
        zlatrd_(&uplo, &n, &nb, a, &lda, e, tau, w, &ldw);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlatrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlatrd_basic();
    print_test_summary("zlatrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
