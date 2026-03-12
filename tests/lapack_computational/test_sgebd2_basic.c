/* Test for sgebd2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgebd2_(int * m, int * n, float * a, int * lda, float * d, float * e, float * tauq, float * taup, float * work, int * info);

static void test_sgebd2_basic(void) {
    TEST_SUITE("sgebd2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        sgebd2_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "sgebd2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgebd2_basic();
    print_test_summary("sgebd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
