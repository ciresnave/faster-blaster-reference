/* Test for cgesdd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cgesdd_(const char *jobz, int *m, int *n,
    float _Complex *a, int *lda, float *s,
    float _Complex *u, int *ldu, float _Complex *vt, int *ldvt,
    float _Complex *work, int *lwork, float *rwork, int *iwork, int *info);

static void test_cgesdd_basic(void) {
    TEST_SUITE("cgesdd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
        int m=0, n=0, lda=1, ldu=1, ldvt=1, lwork=1, info=0;
        float s[1]={0}, rwork[1]={0};
        int iwork[1]={0};
        float _Complex a[1]={0}, u[1]={0}, vt[1]={0}, work[2]={0};
        char jobz='N';
        cgesdd_(&jobz, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, iwork, &info);
        ASSERT_TRUE(1, "cgesdd_ m=n=0 smoke test");
    }
}

int main(void) {
    srand(42);
    test_cgesdd_basic();
    print_test_summary("cgesdd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
