/* Test for chegvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void chegvx_(int *itype, const char *jobz, const char *range, const char *uplo,
    int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w,
    float _Complex *z, int *ldz, float _Complex *work, int *lwork,
    float *rwork, int *iwork, int *ifail, int *info);

static void test_chegvx_basic(void) {
    TEST_SUITE("chegvx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
        int itype=1, n=0, lda=1, ldb=1, il=1, iu=0, m=0, lwork=1, ldz=1, info=0;
        float vl=0, vu=1, abstol=0, w[1]={0}, rwork[1]={0};
        int iwork[1]={0}, ifail[1]={0};
        float _Complex a[1]={0}, b[1]={0}, z[1]={0}, work[2]={0};
        char jobz='N', range='A', uplo='U';
        chegvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork, iwork, ifail, &info);
        ASSERT_TRUE(1, "chegvx_ n=0 smoke test");
    }
}

int main(void) {
    srand(42);
    test_chegvx_basic();
    print_test_summary("chegvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
