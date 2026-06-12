/* Test for stgex2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stgex2_(int *wantq, int *wantz, int *n, float *a, int *lda, float *b, int *ldb, float *q, int *ldq,
                    float *z, int *ldz, int *j1, int *n1, int *n2, float *work, int *lwork, int *info);

static void test_stgex2_basic(void) {
    TEST_SUITE("stgex2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int wantq = 0;
    int wantz = 0;
    int n = 0;
    float a[1] = {0.0f};
    int lda = 1;
    float b[1] = {0.0f};
    int ldb = 1;
    float q[1] = {0.0f};
    int ldq = 1;
    float z[1] = {0.0f};
    int ldz = 1;
    int j1 = 0;
    int n1 = 1;
    int n2 = 1;
    float work[1] = {0.0f};
    int lwork = 1;
    int info = 0;
    stgex2_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &j1, &n1, &n2, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "stgex2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stgex2_basic();
    print_test_summary("stgex2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
