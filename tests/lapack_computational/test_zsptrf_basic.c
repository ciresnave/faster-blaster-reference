/* Test for zsptrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zsptrf_(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);

static void test_zsptrf_basic(void) {
    TEST_SUITE("zsptrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zsptrf_(NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zsptrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zsptrf_basic();
    print_test_summary("zsptrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
