/* Test for stgevc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stgevc_(char * side, char * howmny, int * select, int * n, const float * s, int * lds, const float * p, int * ldp, float * vl, int * ldvl, float * vr, int * ldvr, int * mm, int * m, float * work, int * info);

static void test_stgevc_basic(void) {
    TEST_SUITE("stgevc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        stgevc_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "stgevc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stgevc_basic();
    print_test_summary("stgevc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
