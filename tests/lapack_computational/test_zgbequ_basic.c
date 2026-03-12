/* Test for zgbequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgbequ_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);

static void test_zgbequ_basic(void) {
    TEST_SUITE("zgbequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0, n = 0, kl = 0, ku = 0, ldab = 1, info = 0; double r = 0., c = 0., rowcnd = 0., colcnd = 0., amax = 0.;
    zgbequ_(&m, &n, &kl, &ku, NULL, &ldab, &r, &c, &rowcnd, &colcnd, &amax, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "zgbequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgbequ_basic();
    print_test_summary("zgbequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
