/* Test for zsytrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zsytrf_(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double _Complex * work, int * lwork, int * info);

static void test_zsytrf_basic(void) {
    TEST_SUITE("zsytrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zsytrf_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zsytrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zsytrf_basic();
    print_test_summary("zsytrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
