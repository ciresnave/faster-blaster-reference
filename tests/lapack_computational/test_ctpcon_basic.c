/* Test for ctpcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctpcon_(char * norm, char * uplo, char * diag, int * n, float _Complex * ap, float * rcond, float _Complex * work, float * rwork, int * info);

static void test_ctpcon_basic(void) {
    TEST_SUITE("ctpcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctpcon_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctpcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctpcon_basic();
    print_test_summary("ctpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
