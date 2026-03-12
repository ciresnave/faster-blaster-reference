/* Test for cgetri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgetri_(int *n, float _Complex *a, int *lda, const int *ipiv, float _Complex *work, int *lwork, int *info);

static void test_cgetri_basic(void) {
    TEST_SUITE("cgetri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n0=0,lda0=1,lwork0=1; int ipiv0[1]={0}; int info0=0;
    cgetri_(&n0,NULL,&lda0,ipiv0,NULL,&lwork0,&info0);;
    ASSERT_TRUE(info0 == 0, "cgetri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgetri_basic();
    print_test_summary("cgetri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
