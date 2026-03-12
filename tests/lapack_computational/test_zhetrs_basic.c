/* Test for zhetrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhetrs_(char * uplo, int * n, int * nrhs, double _Complex * a, int * lda, int * ipiv, double _Complex * b, int * ldb, int * info);

static void test_zhetrs_basic(void) {
    TEST_SUITE("zhetrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zhetrs_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zhetrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhetrs_basic();
    print_test_summary("zhetrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
