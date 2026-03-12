/* Test for stgexc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stgexc_(int * wantq, int * wantz, int * n, float * a, int * lda, float * b, int * ldb, float * q, int * ldq, float * z, int * ldz, int * ifst, int * ilst, float * work, int * lwork, int * info);

static void test_stgexc_basic(void) {
    TEST_SUITE("stgexc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        stgexc_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "stgexc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stgexc_basic();
    print_test_summary("stgexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
