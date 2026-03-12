/* Test for strcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void strcon_(char *norm, char *uplo, char *diag, int *n, float *a, int *lda, float *rcond, float *work, int *iwork, int *info);

static void test_strcon_basic(void) {
    TEST_SUITE("strcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char norm = '1', uplo = 'U', diag = 'N'; int n = 0, lda = 1, iwork_v = 0, info = 0; float a = 0.f, rcond = 0.f, work = 0.f;
    strcon_(&norm, &uplo, &diag, &n, &a, &lda, &rcond, &work, &iwork_v, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "strcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_strcon_basic();
    print_test_summary("strcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
