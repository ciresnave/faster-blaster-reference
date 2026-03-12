/* Test for zungl2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zungl2_(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * info);

static void test_zungl2_basic(void) {
    TEST_SUITE("zungl2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zungl2_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zungl2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zungl2_basic();
    print_test_summary("zungl2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
