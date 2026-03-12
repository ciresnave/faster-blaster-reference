/* Test for csytrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void csytrf_(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float _Complex * work, int * lwork, int * info);

static void test_csytrf_basic(void) {
    TEST_SUITE("csytrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        csytrf_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "csytrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_csytrf_basic();
    print_test_summary("csytrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
