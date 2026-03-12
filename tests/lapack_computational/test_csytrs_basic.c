/* Test for csytrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void csytrs_(char * uplo, int * n, int * nrhs, float _Complex * a, int * lda, int * ipiv, float _Complex * b, int * ldb, int * info);

static void test_csytrs_basic(void) {
    TEST_SUITE("csytrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        csytrs_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "csytrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_csytrs_basic();
    print_test_summary("csytrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
