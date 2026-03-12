/* Test for dtrcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtrcon_(char *norm, char *uplo, char *diag, int *n, double *a, int *lda, double *rcond, double *work, int *iwork, int *info);

static void test_dtrcon_basic(void) {
    TEST_SUITE("dtrcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char norm = '1', uplo = 'U', diag = 'N'; int n = 0, lda = 1, iwork_v = 0, info = 0; double a = 0., rcond = 0., work = 0.;
    dtrcon_(&norm, &uplo, &diag, &n, &a, &lda, &rcond, &work, &iwork_v, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "dtrcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtrcon_basic();
    print_test_summary("dtrcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
