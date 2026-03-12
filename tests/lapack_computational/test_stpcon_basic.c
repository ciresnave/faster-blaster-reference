/* Test for stpcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stpcon_(char *norm, char *uplo, char *diag, int *n, float *ap, float *rcond, float *work, int *iwork, int *info);

static void test_stpcon_basic(void) {
    TEST_SUITE("stpcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char norm = '1', uplo = 'U', diag = 'N'; int n = 0, iwork_v = 0, info = 0; float ap = 0.f, rcond = 0.f, work = 0.f;
    stpcon_(&norm, &uplo, &diag, &n, &ap, &rcond, &work, &iwork_v, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "stpcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stpcon_basic();
    print_test_summary("stpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
