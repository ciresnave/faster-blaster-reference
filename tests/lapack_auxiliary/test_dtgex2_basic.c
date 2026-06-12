/* Test for dtgex2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtgex2_(int *wantq, int *wantz, int *n, double *a, int *lda, double *b, int *ldb, double *q, int *ldq,
                    double *z, int *ldz, int *j1, int *n1, int *n2, double *work, int *lwork, int *info);

static void test_dtgex2_basic(void) {
    TEST_SUITE("dtgex2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int wantq = 0;
    int wantz = 0;
    int n = 0;
    double a[1] = {0.0};
    int lda = 1;
    double b[1] = {0.0};
    int ldb = 1;
    double q[1] = {0.0};
    int ldq = 1;
    double z[1] = {0.0};
    int ldz = 1;
    int j1 = 0;
    int n1 = 1;
    int n2 = 1;
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;
    dtgex2_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &j1, &n1, &n2, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "dtgex2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtgex2_basic();
    print_test_summary("dtgex2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
