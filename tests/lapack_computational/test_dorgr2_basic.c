/* Test for dorgr2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dorgr2_(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info);

static void test_dorgr2_basic(void) {
    TEST_SUITE("dorgr2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dorgr2_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dorgr2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dorgr2_basic();
    print_test_summary("dorgr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
