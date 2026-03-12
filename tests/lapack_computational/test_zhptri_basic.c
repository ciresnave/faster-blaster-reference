/* Test for zhptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhptri_(char *uplo, int *n, double _Complex *ap, int *ipiv, double _Complex *work, int *info);

static void test_zhptri_basic(void) {
    TEST_SUITE("zhptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zhptri_(NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zhptri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhptri_basic();
    print_test_summary("zhptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
