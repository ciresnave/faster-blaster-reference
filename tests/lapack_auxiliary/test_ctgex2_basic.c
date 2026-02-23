/* Test for ctgex2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctgex2_(int *wantq, int *wantz, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *q, int *ldq, float _Complex *z, int *ldz, int *j1, int *info);

static void test_ctgex2_basic(void) {
    TEST_SUITE("ctgex2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int wantq = 0;
    int wantz = 0;
    int n = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    float _Complex q[1] = {0.0f};
    int ldq = 1;
    float _Complex z[1] = {0.0f};
    int ldz = 1;
    int j1 = 0;
    int info = 0;
        ctgex2_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &j1, &info);
    ASSERT_TRUE(info == 0, "ctgex2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctgex2_basic();
    print_test_summary("ctgex2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
