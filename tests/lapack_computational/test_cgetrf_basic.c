/* Test for cgetrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgetrf_(int *m, int *n, float _Complex *a, int *lda, int *ipiv, int *info);

static void test_cgetrf_basic(void) {
    TEST_SUITE("cgetrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m0=0,n0=0,lda0=1; int ipiv0[1]={0}; int info0=0;
    cgetrf_(&m0,&n0,NULL,&lda0,ipiv0,&info0);;
    ASSERT_TRUE(info0 == 0, "cgetrf_ smoke test (m=n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgetrf_basic();
    print_test_summary("cgetrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
