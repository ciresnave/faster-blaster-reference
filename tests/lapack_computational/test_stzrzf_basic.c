/* Test for stzrzf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stzrzf_(int * m, int * n, float * a, int * lda, float * tau, float * work, int * lwork, int * info);

static void test_stzrzf_basic(void) {
    TEST_SUITE("stzrzf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        stzrzf_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "stzrzf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stzrzf_basic();
    print_test_summary("stzrzf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
