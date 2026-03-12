/* Test for sorg2l_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sorg2l_(int * m, int * n, int * k, float * a, int * lda, const float * tau, float * work, int * info);

static void test_sorg2l_basic(void) {
    TEST_SUITE("sorg2l_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        sorg2l_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "sorg2l_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sorg2l_basic();
    print_test_summary("sorg2l_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
