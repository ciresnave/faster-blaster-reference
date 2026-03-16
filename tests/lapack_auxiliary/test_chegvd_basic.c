/* Test for chegvd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void chegvd_(int *itype, const char *jobz, const char *uplo,
    int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float *w, float _Complex *work, int *lwork, float *rwork, int *lrwork,
    int *iwork, int *liwork, int *info);

static void test_chegvd_basic(void) {
    TEST_SUITE("chegvd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
        int itype=1, n=0, lda=1, ldb=1, lwork=-1, lrwork=-1, liwork=-1, info=0;
        float w[1]={0}, rwork[1]={0};
        int iwork[1]={0};
        float _Complex a[1]={0}, b[1]={0}, work[2]={0};
        char jobz='N', uplo='U';
        chegvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_TRUE(info == 0, "chegvd_ n=0 smoke test");
    }
}

int main(void) {
    srand(42);
    test_chegvd_basic();
    print_test_summary("chegvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
