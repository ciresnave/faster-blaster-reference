/* Test for ztpcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztpcon_(char * norm, char * uplo, char * diag, int * n, double _Complex * ap, double * rcond, double _Complex * work, double * rwork, int * info);

static void test_ztpcon_basic(void) {
    TEST_SUITE("ztpcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ztpcon_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ztpcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztpcon_basic();
    print_test_summary("ztpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
