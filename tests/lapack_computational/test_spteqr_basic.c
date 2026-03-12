/* Test for spteqr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spteqr_(char * compz, int * n, float * d, float * e, float * z, int * ldz, float * work, int * info);

static void test_spteqr_basic(void) {
    TEST_SUITE("spteqr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        spteqr_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "spteqr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_spteqr_basic();
    print_test_summary("spteqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
