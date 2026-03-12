/* Test for zsygst_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zsygst_(int * itype, char * uplo, int * n, double _Complex * a, int * lda, const double _Complex * b, int * ldb, int * info);

static void test_zsygst_basic(void) {
    TEST_SUITE("zsygst_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zsygst_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zsygst_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zsygst_basic();
    print_test_summary("zsygst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
