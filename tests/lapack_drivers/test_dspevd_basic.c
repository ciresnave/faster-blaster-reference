/* Test for dspevd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dspevd_(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);

static void test_dspevd_basic(void) {
    TEST_SUITE("dspevd_ basic");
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
    int lwork = 1;
    int iwork = 0;
    int liwork = 0;
    int info = 0;
        dspevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, &iwork, &liwork, &info);
    ASSERT_TRUE(info == 0, "dspevd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dspevd_basic();
    print_test_summary("dspevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
