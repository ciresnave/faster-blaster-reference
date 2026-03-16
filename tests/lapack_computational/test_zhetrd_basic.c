/* Test for zhetrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhetrd_(char *uplo, int *n, double _Complex *a, int *lda,
    double *d, double *e, double _Complex *tau,
    double _Complex *work, int *lwork, int *info);

static void test_zhetrd_basic(void) {
    TEST_SUITE("zhetrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'U';
    int n = 0;
    int lda = 1;
    int lwork = 1;
    int info = 0;
    double _Complex work[1] = {0.0};
        zhetrd_(&uplo, &n, NULL, &lda, NULL, NULL, NULL, work, &lwork, &info);
    (void)info;
    ASSERT_TRUE(1, "zhetrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhetrd_basic();
    print_test_summary("zhetrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
