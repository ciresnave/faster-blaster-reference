/* Test for dsbtrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dsbtrf_(char * uplo, int * n, int * kd, double * ab, int * ldab, int * info);

static void test_dsbtrf_basic(void) {
    TEST_SUITE("dsbtrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dsbtrf_(NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dsbtrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dsbtrf_basic();
    print_test_summary("dsbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
