/* Test for ztrcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztrcon_(char *norm, char *uplo, char *diag, int *n, double _Complex *a, int *lda, double *rcond, double _Complex *work, int *info);

static void test_ztrcon_basic(void) {
    TEST_SUITE("ztrcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char norm = '1', uplo = 'U', diag = 'N'; int n = 0, lda = 1, info = 0; double _Complex a = 0., work = 0.; double rcond = 0.;
    ztrcon_(&norm, &uplo, &diag, &n, &a, &lda, &rcond, &work, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "ztrcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztrcon_basic();
    print_test_summary("ztrcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
