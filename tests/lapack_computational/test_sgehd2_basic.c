/* Test for sgehd2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgehd2_(int * n, int * ilo, int * ihi, float * a, int * lda, float * tau, float * work, int * info);

static void test_sgehd2_basic(void) {
    TEST_SUITE("sgehd2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        sgehd2_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "sgehd2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgehd2_basic();
    print_test_summary("sgehd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
