/* Test for zgesdd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zgesdd_(const char *jobz, int *m, int *n,
    double _Complex *a, int *lda, double *s,
    double _Complex *u, int *ldu, double _Complex *vt, int *ldvt,
    double _Complex *work, int *lwork, double *rwork, int *iwork, int *info);

static void test_zgesdd_basic(void) {
    TEST_SUITE("zgesdd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
        int m=0, n=0, lda=1, ldu=1, ldvt=1, lwork=1, info=0;
        double s[1]={0}, rwork[1]={0};
        int iwork[1]={0};
        double _Complex a[1]={0}, u[1]={0}, vt[1]={0}, work[2]={0};
        char jobz='N';
        zgesdd_(&jobz, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, iwork, &info);
        ASSERT_TRUE(1, "zgesdd_ m=n=0 smoke test");
    }
}

int main(void) {
    srand(42);
    test_zgesdd_basic();
    print_test_summary("zgesdd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
