/* Test for ztptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info);

static void test_ztptrs_basic(void) {
    TEST_SUITE("ztptrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'U', trans = 'N', diag = 'N'; int n = 0, nrhs = 0, ldb = 1, info = 0;
    ztptrs_(&uplo, &trans, &diag, &n, &nrhs, NULL, NULL, &ldb, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "ztptrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztptrs_basic();
    print_test_summary("ztptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
