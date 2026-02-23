/* Test for zhbgv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb, int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info);

static void test_zhbgv_basic(void) {
    TEST_SUITE("zhbgv_ basic");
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
    double rwork[1] = {0.0};
    int info = 0;
        zhbgv_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, rwork, &info);
    ASSERT_TRUE(info == 0, "zhbgv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhbgv_basic();
    print_test_summary("zhbgv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
