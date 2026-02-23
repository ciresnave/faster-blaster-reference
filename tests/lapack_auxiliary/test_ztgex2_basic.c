/* Test for ztgex2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztgex2_(int *wantq, int *wantz, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb, double _Complex *q, int *ldq, double _Complex *z, int *ldz, int *j1, int *info);

static void test_ztgex2_basic(void) {
    TEST_SUITE("ztgex2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int wantq = 0;
    int wantz = 0;
    int n = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex b[1] = {0.0};
    int ldb = 1;
    double _Complex q[1] = {0.0};
    int ldq = 1;
    double _Complex z[1] = {0.0};
    int ldz = 1;
    int j1 = 0;
    int info = 0;
        ztgex2_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &j1, &info);
    ASSERT_TRUE(info == 0, "ztgex2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztgex2_basic();
    print_test_summary("ztgex2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
