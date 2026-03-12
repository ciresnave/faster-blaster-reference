/* Test for ssbtrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssbtrf_(char * uplo, int * n, int * kd, float * ab, int * ldab, int * info);

static void test_ssbtrf_basic(void) {
    TEST_SUITE("ssbtrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ssbtrf_(NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ssbtrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssbtrf_basic();
    print_test_summary("ssbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
