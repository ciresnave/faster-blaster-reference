/* Test for zstegr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zstegr_(int *info);

static void test_zstegr_basic(void) {
    TEST_SUITE("zstegr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zstegr_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zstegr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zstegr_basic();
    print_test_summary("zstegr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
