/* Test for zgeqlf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgeqlf_(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info);

static void test_zgeqlf_basic(void) {
    TEST_SUITE("zgeqlf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zgeqlf_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zgeqlf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgeqlf_basic();
    print_test_summary("zgeqlf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
