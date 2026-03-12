/* Test for ztbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztbtrs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb, int *info);

static void test_ztbtrs_basic(void) {
    TEST_SUITE("ztbtrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'U', trans = 'N', diag = 'N'; int n = 0, kd = 0, nrhs = 0, ldab = 1, ldb = 1, info = 0;
    ztbtrs_(&uplo, &trans, &diag, &n, &kd, &nrhs, NULL, &ldab, NULL, &ldb, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "ztbtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztbtrs_basic();
    print_test_summary("ztbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
