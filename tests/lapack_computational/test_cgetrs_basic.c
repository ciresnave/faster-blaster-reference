/* Test for cgetrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgetrs_(const char *trans, int *n, int *nrhs, const float _Complex *a, int *lda, const int *ipiv, float _Complex *b, int *ldb, int *info);

static void test_cgetrs_basic(void) {
    TEST_SUITE("cgetrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char tr='N'; int n0=0,nrhs0=0,lda0=1,ldb0=1; int ipiv0[1]={0}; int info0=0;
    cgetrs_(&tr,&n0,&nrhs0,NULL,&lda0,ipiv0,NULL,&ldb0,&info0);;
    ASSERT_TRUE(info0 == 0, "cgetrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgetrs_basic();
    print_test_summary("cgetrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
