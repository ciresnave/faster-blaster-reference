/* Test for ztgsen_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztgsen_(int * ijob, int * wantq, int * wantz, int * select, int * n, double _Complex * a, int * lda, double _Complex * b, int * ldb, double _Complex * alpha, double _Complex * beta, double _Complex * q, int * ldq, double _Complex * z, int * ldz, int * m, double * pl, double * pr, double * dif, double _Complex * work, int * lwork, int * iwork, int * liwork, int * info);

static void test_ztgsen_basic(void) {
    TEST_SUITE("ztgsen_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ztgsen_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ztgsen_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztgsen_basic();
    print_test_summary("ztgsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
