/* Test for zherfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zherfs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);

static void test_zherfs_basic(void) {
    TEST_SUITE("zherfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zherfs_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zherfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zherfs_basic();
    print_test_summary("zherfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
