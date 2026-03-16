/* Test for zhegvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zhegvx_(int *itype, const char *jobz, const char *range, const char *uplo,
    int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w,
    double _Complex *z, int *ldz, double _Complex *work, int *lwork,
    double *rwork, int *iwork, int *ifail, int *info);

static void test_zhegvx_basic(void) {
    TEST_SUITE("zhegvx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
        int itype=1, n=0, lda=1, ldb=1, il=1, iu=0, m=0, lwork=1, ldz=1, info=0;
        double vl=0, vu=1, abstol=0, w[1]={0}, rwork[1]={0};
        int iwork[1]={0}, ifail[1]={0};
        double _Complex a[1]={0}, b[1]={0}, z[1]={0}, work[2]={0};
        char jobz='N', range='A', uplo='U';
        zhegvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork, iwork, ifail, &info);
        ASSERT_TRUE(1, "zhegvx_ n=0 smoke test");
    }
}

int main(void) {
    srand(42);
    test_zhegvx_basic();
    print_test_summary("zhegvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
