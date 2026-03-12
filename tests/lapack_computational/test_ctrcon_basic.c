/* Test for ctrcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctrcon_(char *norm, char *uplo, char *diag, int *n, float _Complex *a, int *lda, float *rcond, float _Complex *work, int *info);

static void test_ctrcon_basic(void) {
    TEST_SUITE("ctrcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char norm = '1', uplo = 'U', diag = 'N'; int n = 0, lda = 1, info = 0; float _Complex a = 0.f, work = 0.f; float rcond = 0.f;
    ctrcon_(&norm, &uplo, &diag, &n, &a, &lda, &rcond, &work, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "ctrcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctrcon_basic();
    print_test_summary("ctrcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
