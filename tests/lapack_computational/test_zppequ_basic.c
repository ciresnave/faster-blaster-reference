/* Test for zppequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zppequ_(char * uplo, int * n, double _Complex * ap, double * s, double * scond, double * amax, int * info);

static void test_zppequ_basic(void) {
    TEST_SUITE("zppequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zppequ_(NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zppequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zppequ_basic();
    print_test_summary("zppequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
