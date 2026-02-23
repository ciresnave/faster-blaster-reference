/* Test for dsytrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dsytrd_(char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, double *work, int *lwork, int *info);

static void test_dsytrd_basic(void) {
    TEST_SUITE("dsytrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    double a[1] = {0.0};
    int lda = 1;
    double d[1] = {0.0};
    double e[1] = {0.0};
    double tau[1] = {0.0};
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;
        dsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "dsytrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dsytrd_basic();
    print_test_summary("dsytrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
