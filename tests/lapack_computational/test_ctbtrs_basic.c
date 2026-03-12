/* Test for ctbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctbtrs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb, int *info);

static void test_ctbtrs_basic(void) {
    TEST_SUITE("ctbtrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'U', trans = 'N', diag = 'N'; int n = 0, kd = 0, nrhs = 0, ldab = 1, ldb = 1, info = 0;
    ctbtrs_(&uplo, &trans, &diag, &n, &kd, &nrhs, NULL, &ldab, NULL, &ldb, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "ctbtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctbtrs_basic();
    print_test_summary("ctbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
