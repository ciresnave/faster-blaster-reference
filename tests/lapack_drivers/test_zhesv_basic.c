/* Test for zhesv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhesv_(char *uplo, int *n, int *nrhs, _Complex double *a, int *lda, int *ipiv, _Complex double *b, int *ldb, _Complex double *work, int *lwork, int *info);

static void test_zhesv_basic(void) {
    TEST_SUITE("zhesv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    int ipiv = 0;
    double _Complex b[1] = {0.0};
    int ldb = 1;
    double _Complex work[1] = {0.0};
    int lwork = 1;
    int info = 0;
        zhesv_(&uplo, &n, &nrhs, a, &lda, &ipiv, b, &ldb, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "zhesv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhesv_basic();
    print_test_summary("zhesv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
