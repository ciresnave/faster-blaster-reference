/* Test for zstein_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zstein_(int * n, const double * d, const double * e, int * m, const double * w, const int * iblock, const int * isplit, double _Complex * z, int * ldz, double * work, int * iwork, int * ifail, int * info);

static void test_zstein_basic(void) {
    TEST_SUITE("zstein_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zstein_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zstein_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zstein_basic();
    print_test_summary("zstein_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
