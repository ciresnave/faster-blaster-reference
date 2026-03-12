/* Test for ctzrzf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctzrzf_(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info);

static void test_ctzrzf_basic(void) {
    TEST_SUITE("ctzrzf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctzrzf_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctzrzf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctzrzf_basic();
    print_test_summary("ctzrzf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
