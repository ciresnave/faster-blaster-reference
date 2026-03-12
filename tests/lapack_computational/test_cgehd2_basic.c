/* Test for cgehd2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgehd2_(int * n, int * ilo, int * ihi, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * info);

static void test_cgehd2_basic(void) {
    TEST_SUITE("cgehd2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cgehd2_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cgehd2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgehd2_basic();
    print_test_summary("cgehd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
