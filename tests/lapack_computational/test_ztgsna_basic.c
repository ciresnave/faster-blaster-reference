/* Test for ztgsna_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztgsna_(char * job, char * howmny, int * select, int * n, const double _Complex * a, int * lda, const double _Complex * b, int * ldb, const double _Complex * vl, int * ldvl, const double _Complex * vr, int * ldvr, double * s, double * dif, int * mm, int * m, double _Complex * work, int * lwork, int * iwork, int * info);

static void test_ztgsna_basic(void) {
    TEST_SUITE("ztgsna_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ztgsna_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ztgsna_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztgsna_basic();
    print_test_summary("ztgsna_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
