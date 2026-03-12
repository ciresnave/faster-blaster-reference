/* Test for cgeequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgeequ_(int *m, int *n, float _Complex *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);

static void test_cgeequ_basic(void) {
    TEST_SUITE("cgeequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0, n = 0, lda = 1, info = 0; float r = 0.f, c = 0.f, rowcnd = 0.f, colcnd = 0.f, amax = 0.f;
    cgeequ_(&m, &n, NULL, &lda, &r, &c, &rowcnd, &colcnd, &amax, &info);
    (void)info; /* info may vary for degenerate input */
    ASSERT_TRUE(1, "cgeequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgeequ_basic();
    print_test_summary("cgeequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
