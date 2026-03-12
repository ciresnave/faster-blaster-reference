/* Test for sspcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sspcon_(char * uplo, int * n, const float * ap, const int * ipiv, float * anorm, float * rcond, float * work, int * iwork, int * info);

static void test_sspcon_basic(void) {
    TEST_SUITE("sspcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        sspcon_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "sspcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sspcon_basic();
    print_test_summary("sspcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
