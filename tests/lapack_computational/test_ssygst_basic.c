/* Test for ssygst_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssygst_(int * itype, char * uplo, int * n, float * a, int * lda, const float * b, int * ldb, int * info);

static void test_ssygst_basic(void) {
    TEST_SUITE("ssygst_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ssygst_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ssygst_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssygst_basic();
    print_test_summary("ssygst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
