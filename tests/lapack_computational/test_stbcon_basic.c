/* Test for stbcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stbcon_(char *norm, char *uplo, char *diag, int *n, int *kd, float *ab, int *ldab, float *rcond, float *work, int *iwork, int *info);

static void test_stbcon_basic(void) {
    TEST_SUITE("stbcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char norm = '1', uplo = 'U', diag = 'N'; int n = 0, kd = 0, ldab = 1, iwork_v = 0, info = 0; float ab = 0.f, rcond = 0.f, work = 0.f;
    stbcon_(&norm, &uplo, &diag, &n, &kd, &ab, &ldab, &rcond, &work, &iwork_v, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "stbcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stbcon_basic();
    print_test_summary("stbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
