/* Test for zhbgvd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb, int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static void test_zhbgvd_basic(void) {
    TEST_SUITE("zhbgvd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobz = 'N';
    char uplo = 'N';
    int n = 0;
    int ka = 0;
    int kb = 0;
    double _Complex ab[1] = {0.0};
    int ldab = 0;
    double _Complex bb[1] = {0.0};
    int ldbb = 0;
    double w[1] = {0.0};
    double _Complex z[1] = {0.0};
    int ldz = 1;
    double _Complex work[1] = {0.0};
    int lwork = 1;
    double rwork[1] = {0.0};
    int lrwork = 0;
    int iwork = 0;
    int liwork = 0;
    int info = 0;
        zhbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, &iwork, &liwork, &info);
    ASSERT_TRUE(info == 0, "zhbgvd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhbgvd_basic();
    print_test_summary("zhbgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
