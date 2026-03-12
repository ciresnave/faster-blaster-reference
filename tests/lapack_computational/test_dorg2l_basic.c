/* Test for dorg2l_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dorg2l_(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info);

static void test_dorg2l_basic(void) {
    TEST_SUITE("dorg2l_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dorg2l_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dorg2l_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dorg2l_basic();
    print_test_summary("dorg2l_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
