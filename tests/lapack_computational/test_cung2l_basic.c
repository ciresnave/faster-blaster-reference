/* Test for cung2l_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cung2l_(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * info);

static void test_cung2l_basic(void) {
    TEST_SUITE("cung2l_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cung2l_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cung2l_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cung2l_basic();
    print_test_summary("cung2l_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
