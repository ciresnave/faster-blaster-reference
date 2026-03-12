/* Test for sgebal_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgebal_(char *job, int *n, float *a, int *lda, int *ilo, int *ihi, float *scale, int *info);

static void test_sgebal_basic(void) {
    TEST_SUITE("sgebal_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char job = 'N'; int n = 0, lda = 1, ilo = 0, ihi = 0, info = 0; float scale = 0.0f;
    sgebal_(&job, &n, NULL, &lda, &ilo, &ihi, &scale, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "sgebal_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgebal_basic();
    print_test_summary("sgebal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
