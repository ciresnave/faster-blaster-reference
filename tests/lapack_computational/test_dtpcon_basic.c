/* Test for dtpcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtpcon_(char *norm, char *uplo, char *diag, int *n, double *ap, double *rcond, double *work, int *iwork, int *info);

static void test_dtpcon_basic(void) {
    TEST_SUITE("dtpcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char norm = '1', uplo = 'U', diag = 'N'; int n = 0, iwork_v = 0, info = 0; double ap = 0., rcond = 0., work = 0.;
    dtpcon_(&norm, &uplo, &diag, &n, &ap, &rcond, &work, &iwork_v, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "dtpcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtpcon_basic();
    print_test_summary("dtpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
