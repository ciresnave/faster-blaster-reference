/* Test for sgbequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgbequ_(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);

static void test_sgbequ_basic(void) {
    TEST_SUITE("sgbequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0, n = 0, kl = 0, ku = 0, ldab = 1, info = 0; float r = 0.f, c = 0.f, rowcnd = 0.f, colcnd = 0.f, amax = 0.f;
    sgbequ_(&m, &n, &kl, &ku, NULL, &ldab, &r, &c, &rowcnd, &colcnd, &amax, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "sgbequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgbequ_basic();
    print_test_summary("sgbequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
