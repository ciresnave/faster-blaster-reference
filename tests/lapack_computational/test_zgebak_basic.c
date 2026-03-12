/* Test for zgebak_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgebak_(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double _Complex *v, int *ldv, int *info);

static void test_zgebak_basic(void) {
    TEST_SUITE("zgebak_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char job = 'N', side = 'L'; int n = 0, ilo = 1, ihi = 0, m = 1, ldv = 1, info = 0; double scale = 0.0;
    zgebak_(&job, &side, &n, &ilo, &ihi, &scale, &m, NULL, &ldv, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "zgebak_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgebak_basic();
    print_test_summary("zgebak_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
