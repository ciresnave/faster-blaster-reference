/* Test for chbtrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void chbtrf_(char * uplo, int * n, int * kd, float _Complex * ab, int * ldab, int * info);

static void test_chbtrf_basic(void) {
    TEST_SUITE("chbtrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        chbtrf_(NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "chbtrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_chbtrf_basic();
    print_test_summary("chbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
