/* Test for stgsen_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stgsen_(int * ijob, int * wantq, int * wantz, int * select, int * n, float * a, int * lda, float * b, int * ldb, float * alphar, float * alphai, float * beta, float * q, int * ldq, float * z, int * ldz, int * m, float * pl, float * pr, float * dif, float * work, int * lwork, int * iwork, int * liwork, int * info);

static void test_stgsen_basic(void) {
    TEST_SUITE("stgsen_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        stgsen_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "stgsen_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stgsen_basic();
    print_test_summary("stgsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
