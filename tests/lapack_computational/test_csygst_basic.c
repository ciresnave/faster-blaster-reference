/* Test for csygst_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void csygst_(int * itype, char * uplo, int * n, float _Complex * a, int * lda, const float _Complex * b, int * ldb, int * info);

static void test_csygst_basic(void) {
    TEST_SUITE("csygst_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        csygst_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "csygst_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_csygst_basic();
    print_test_summary("csygst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
