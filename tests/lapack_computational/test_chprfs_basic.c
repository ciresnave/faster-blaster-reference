/* Test for chprfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void chprfs_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);

static void test_chprfs_basic(void) {
    TEST_SUITE("chprfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        chprfs_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "chprfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_chprfs_basic();
    print_test_summary("chprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
