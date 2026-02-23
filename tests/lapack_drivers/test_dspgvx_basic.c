/* Test for dspgvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dspgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, double *ap, double *bp, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);

static void test_dspgvx_basic(void) {
    TEST_SUITE("dspgvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int itype = 0;
    char jobz = 'N';
    char range = 'N';
    char uplo = 'N';
    int n = 0;
    double ap[1] = {0.0};
    double bp[1] = {0.0};
    double vl[1] = {0.0};
    double vu[1] = {0.0};
    int il = 0;
    int iu = 0;
    double abstol[1] = {0.0};
    int m = 0;
    double w[1] = {0.0};
    double z[1] = {0.0};
    int ldz = 1;
    double work[1] = {0.0};
    int iwork = 0;
    int ifail = 0;
    int info = 0;
        dspgvx_(&itype, &jobz, &range, &uplo, &n, ap, bp, vl, vu, &il, &iu, abstol, &m, w, z, &ldz, work, &iwork, &ifail, &info);
    ASSERT_TRUE(info == 0, "dspgvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dspgvx_basic();
    print_test_summary("dspgvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
