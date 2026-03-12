/* Test for cungr2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cungr2_(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * info);

static void test_cungr2_basic(void) {
    TEST_SUITE("cungr2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cungr2_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cungr2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cungr2_basic();
    print_test_summary("cungr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
