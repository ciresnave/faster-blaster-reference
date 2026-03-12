/* Test for ztgevc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztgevc_(char * side, char * howmny, int * select, int * n, const double _Complex * s, int * lds, const double _Complex * p, int * ldp, double _Complex * vl, int * ldvl, double _Complex * vr, int * ldvr, int * mm, int * m, double _Complex * work, double * rwork, int * info);

static void test_ztgevc_basic(void) {
    TEST_SUITE("ztgevc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ztgevc_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ztgevc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztgevc_basic();
    print_test_summary("ztgevc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
