/* Test for dlatrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlatrd_(char *uplo, int *n, int *nb, double *a, int *lda, double *e, double *tau, double *w, int *ldw);

static void test_dlatrd_basic(void) {
    TEST_SUITE("dlatrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nb = 0;
    double a[1] = {0.0};
    int lda = 1;
    double e[1] = {0.0};
    double tau[1] = {0.0};
    double w[1] = {0.0};
    int ldw = 0;
        dlatrd_(&uplo, &n, &nb, a, &lda, e, tau, w, &ldw);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlatrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlatrd_basic();
    print_test_summary("dlatrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
