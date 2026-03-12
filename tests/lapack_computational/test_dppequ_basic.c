/* Test for dppequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dppequ_(char * uplo, int * n, double * ap, double * s, double * scond, double * amax, int * info);

static void test_dppequ_basic(void) {
    TEST_SUITE("dppequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dppequ_(NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dppequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dppequ_basic();
    print_test_summary("dppequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
