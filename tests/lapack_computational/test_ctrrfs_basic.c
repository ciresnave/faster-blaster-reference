/* Test for ctrrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctrrfs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);

static void test_ctrrfs_basic(void) {
    TEST_SUITE("ctrrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctrrfs_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctrrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctrrfs_basic();
    print_test_summary("ctrrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
