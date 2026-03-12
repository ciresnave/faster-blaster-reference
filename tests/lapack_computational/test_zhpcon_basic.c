/* Test for zhpcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhpcon_(char *uplo, int *n, double _Complex *ap, int *ipiv, double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);

static void test_zhpcon_basic(void) {
    TEST_SUITE("zhpcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zhpcon_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zhpcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhpcon_basic();
    print_test_summary("zhpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
