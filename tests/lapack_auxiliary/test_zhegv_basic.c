/* Test for zhegv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zhegv_(int *itype, const char *jobz, const char *uplo,
    int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double *w, double _Complex *work, int *lwork, double *rwork, int *info);

static void test_zhegv_basic(void) {
    TEST_SUITE("zhegv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
        int itype=1, n=0, lda=1, ldb=1, lwork=-1, info=0;
        double w[1]={0}, rwork[1]={0};
        double _Complex a[1]={0}, b[1]={0}, work[2]={0};
        char jobz='N', uplo='U';
        zhegv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_TRUE(info == 0, "zhegv_ n=0 smoke test");
    }
}

int main(void) {
    srand(42);
    test_zhegv_basic();
    print_test_summary("zhegv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
