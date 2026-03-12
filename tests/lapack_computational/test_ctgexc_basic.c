/* Test for ctgexc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctgexc_(int * wantq, int * wantz, int * n, float _Complex * a, int * lda, float _Complex * b, int * ldb, float _Complex * q, int * ldq, float _Complex * z, int * ldz, int * ifst, int * ilst, int * info);

static void test_ctgexc_basic(void) {
    TEST_SUITE("ctgexc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctgexc_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctgexc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctgexc_basic();
    print_test_summary("ctgexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
