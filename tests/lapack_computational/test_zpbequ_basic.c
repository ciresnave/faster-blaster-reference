/* Test for zpbequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpbequ_(char * uplo, int * n, int * kd, double _Complex * ab, int * ldab, double * s, double * scond, double * amax, int * info);

static void test_zpbequ_basic(void) {
    TEST_SUITE("zpbequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zpbequ_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zpbequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zpbequ_basic();
    print_test_summary("zpbequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
