/* Test for zgetrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgetrf_(int *m, int *n, double _Complex *a, int *lda, int *ipiv, int *info);

static void test_zgetrf_basic(void) {
    TEST_SUITE("zgetrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m0=0,n0=0,lda0=1; int ipiv0[1]={0}; int info0=0;
    zgetrf_(&m0,&n0,NULL,&lda0,ipiv0,&info0);;
    ASSERT_TRUE(info0 == 0, "zgetrf_ smoke test (m=n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgetrf_basic();
    print_test_summary("zgetrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
