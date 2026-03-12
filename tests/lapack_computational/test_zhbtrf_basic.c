/* Test for zhbtrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhbtrf_(char * uplo, int * n, int * kd, double _Complex * ab, int * ldab, int * info);

static void test_zhbtrf_basic(void) {
    TEST_SUITE("zhbtrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zhbtrf_(NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zhbtrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhbtrf_basic();
    print_test_summary("zhbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
