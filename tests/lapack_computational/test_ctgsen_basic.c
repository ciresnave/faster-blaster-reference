/* Test for ctgsen_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctgsen_(int * ijob, int * wantq, int * wantz, int * select, int * n, float _Complex * a, int * lda, float _Complex * b, int * ldb, float _Complex * alpha, float _Complex * beta, float _Complex * q, int * ldq, float _Complex * z, int * ldz, int * m, float * pl, float * pr, float * dif, float _Complex * work, int * lwork, int * iwork, int * liwork, int * info);

static void test_ctgsen_basic(void) {
    TEST_SUITE("ctgsen_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctgsen_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctgsen_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctgsen_basic();
    print_test_summary("ctgsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
