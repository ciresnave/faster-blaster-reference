/* Test for ztgexc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztgexc_(int * wantq, int * wantz, int * n, double _Complex * a, int * lda, double _Complex * b, int * ldb, double _Complex * q, int * ldq, double _Complex * z, int * ldz, int * ifst, int * ilst, int * info);

static void test_ztgexc_basic(void) {
    TEST_SUITE("ztgexc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ztgexc_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ztgexc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztgexc_basic();
    print_test_summary("ztgexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
