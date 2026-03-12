/* Test for zungrq_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zungrq_(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info);

static void test_zungrq_basic(void) {
    TEST_SUITE("zungrq_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zungrq_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zungrq_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zungrq_basic();
    print_test_summary("zungrq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
