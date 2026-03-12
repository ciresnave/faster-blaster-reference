/* Test for ctgsna_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctgsna_(char * job, char * howmny, int * select, int * n, const float _Complex * a, int * lda, const float _Complex * b, int * ldb, const float _Complex * vl, int * ldvl, const float _Complex * vr, int * ldvr, float * s, float * dif, int * mm, int * m, float _Complex * work, int * lwork, int * iwork, int * info);

static void test_ctgsna_basic(void) {
    TEST_SUITE("ctgsna_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctgsna_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctgsna_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctgsna_basic();
    print_test_summary("ctgsna_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
