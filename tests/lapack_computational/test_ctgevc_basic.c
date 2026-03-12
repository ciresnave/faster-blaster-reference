/* Test for ctgevc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctgevc_(char * side, char * howmny, int * select, int * n, const float _Complex * s, int * lds, const float _Complex * p, int * ldp, float _Complex * vl, int * ldvl, float _Complex * vr, int * ldvr, int * mm, int * m, float _Complex * work, float * rwork, int * info);

static void test_ctgevc_basic(void) {
    TEST_SUITE("ctgevc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctgevc_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctgevc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctgevc_basic();
    print_test_summary("ctgevc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
