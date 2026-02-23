/* Test for dspgv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dspgv_(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w, double *z, int *ldz, double *work, int *info);

static void test_dspgv_basic(void) {
    TEST_SUITE("dspgv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int itype = 0;
    char jobz = 'N';
    char uplo = 'N';
    int n = 0;
    double ap[1] = {0.0};
    double bp[1] = {0.0};
    double w[1] = {0.0};
    double z[1] = {0.0};
    int ldz = 1;
    double work[1] = {0.0};
    int info = 0;
        dspgv_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &info);
    ASSERT_TRUE(info == 0, "dspgv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dspgv_basic();
    print_test_summary("dspgv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
