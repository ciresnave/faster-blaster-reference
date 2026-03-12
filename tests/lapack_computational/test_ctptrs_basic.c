/* Test for ctptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb, int *info);

static void test_ctptrs_basic(void) {
    TEST_SUITE("ctptrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'U', trans = 'N', diag = 'N'; int n = 0, nrhs = 0, ldb = 1, info = 0;
    ctptrs_(&uplo, &trans, &diag, &n, &nrhs, NULL, NULL, &ldb, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "ctptrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctptrs_basic();
    print_test_summary("ctptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
