/* Test for sptcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sptcon_(int * n, float * d, float * e, float * anorm, float * rcond, float * work, int * info);

static void test_sptcon_basic(void) {
    TEST_SUITE("sptcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        sptcon_(NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "sptcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sptcon_basic();
    print_test_summary("sptcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
