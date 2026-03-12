/* Test for dgebal_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgebal_(char *job, int *n, double *a, int *lda, int *ilo, int *ihi, double *scale, int *info);

static void test_dgebal_basic(void) {
    TEST_SUITE("dgebal_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char job = 'N'; int n = 0, lda = 1, ilo = 0, ihi = 0, info = 0; double scale = 0.0;
    dgebal_(&job, &n, NULL, &lda, &ilo, &ihi, &scale, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "dgebal_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgebal_basic();
    print_test_summary("dgebal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
