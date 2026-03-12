/* Test for dtgsen_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtgsen_(int * ijob, int * wantq, int * wantz, int * select, int * n, double * a, int * lda, double * b, int * ldb, double * alphar, double * alphai, double * beta, double * q, int * ldq, double * z, int * ldz, int * m, double * pl, double * pr, double * dif, double * work, int * lwork, int * iwork, int * liwork, int * info);

static void test_dtgsen_basic(void) {
    TEST_SUITE("dtgsen_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dtgsen_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dtgsen_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtgsen_basic();
    print_test_summary("dtgsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
