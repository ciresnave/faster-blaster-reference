/* Test for zgetrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgetrs_(const char *trans, int *n, int *nrhs, const double _Complex *a, int *lda, const int *ipiv, double _Complex *b, int *ldb, int *info);

static void test_zgetrs_basic(void) {
    TEST_SUITE("zgetrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char tr='N'; int n0=0,nrhs0=0,lda0=1,ldb0=1; int ipiv0[1]={0}; int info0=0;
    zgetrs_(&tr,&n0,&nrhs0,NULL,&lda0,ipiv0,NULL,&ldb0,&info0);;
    ASSERT_TRUE(info0 == 0, "zgetrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgetrs_basic();
    print_test_summary("zgetrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
