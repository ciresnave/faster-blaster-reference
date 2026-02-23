/* Test for zhbev_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhbev_(char *jobz, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info);

static void test_zhbev_basic(void) {
    TEST_SUITE("zhbev_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobz = 'N';
    char uplo = 'N';
    int n = 0;
    int kd = 0;
    double _Complex ab[1] = {0.0};
    int ldab = 0;
    double w[1] = {0.0};
    double _Complex z[1] = {0.0};
    int ldz = 1;
    double _Complex work[1] = {0.0};
    double rwork[1] = {0.0};
    int info = 0;
        zhbev_(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, rwork, &info);
    ASSERT_TRUE(info == 0, "zhbev_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhbev_basic();
    print_test_summary("zhbev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
