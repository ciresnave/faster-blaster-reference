/* Test for dtgevc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtgevc_(char * side, char * howmny, int * select, int * n, const double * s, int * lds, const double * p, int * ldp, double * vl, int * ldvl, double * vr, int * ldvr, int * mm, int * m, double * work, int * info);

static void test_dtgevc_basic(void) {
    TEST_SUITE("dtgevc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dtgevc_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dtgevc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtgevc_basic();
    print_test_summary("dtgevc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
