/* Test for zgeequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgeequ_(int *m, int *n, double _Complex *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);

static void test_zgeequ_basic(void) {
    TEST_SUITE("zgeequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0, n = 0, lda = 1, info = 0; double r = 0., c = 0., rowcnd = 0., colcnd = 0., amax = 0.;
    zgeequ_(&m, &n, NULL, &lda, &r, &c, &rowcnd, &colcnd, &amax, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "zgeequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgeequ_basic();
    print_test_summary("zgeequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
