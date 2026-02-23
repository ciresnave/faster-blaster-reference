/* Test for dspev_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dspev_(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work, int *info);

static void test_dspev_basic(void) {
    TEST_SUITE("dspev_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobz = 'N';
    char uplo = 'N';
    int n = 0;
    double ap[1] = {0.0};
    double w[1] = {0.0};
    double z[1] = {0.0};
    int ldz = 1;
    double work[1] = {0.0};
    int info = 0;
        dspev_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &info);
    ASSERT_TRUE(info == 0, "dspev_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dspev_basic();
    print_test_summary("dspev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
