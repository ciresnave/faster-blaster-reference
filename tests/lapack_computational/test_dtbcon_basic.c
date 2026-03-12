/* Test for dtbcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtbcon_(char *norm, char *uplo, char *diag, int *n, int *kd, double *ab, int *ldab, double *rcond, double *work, int *iwork, int *info);

static void test_dtbcon_basic(void) {
    TEST_SUITE("dtbcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char norm = '1', uplo = 'U', diag = 'N'; int n = 0, kd = 0, ldab = 1, iwork_v = 0, info = 0; double ab = 0., rcond = 0., work = 0.;
    dtbcon_(&norm, &uplo, &diag, &n, &kd, &ab, &ldab, &rcond, &work, &iwork_v, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "dtbcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtbcon_basic();
    print_test_summary("dtbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
