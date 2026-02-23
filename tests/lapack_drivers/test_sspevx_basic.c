/* Test for sspevx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sspevx_(char *jobz, char *range, char *uplo, int *n, float *ap, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *ifail, int *info);

static void test_sspevx_basic(void) {
    TEST_SUITE("sspevx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobz = 'N';
    char range = 'N';
    char uplo = 'N';
    int n = 0;
    float ap[1] = {0.0f};
    float vl[1] = {0.0f};
    float vu[1] = {0.0f};
    int il = 0;
    int iu = 0;
    float abstol[1] = {0.0f};
    int m = 0;
    float w[1] = {0.0f};
    float z[1] = {0.0f};
    int ldz = 1;
    float work[1] = {0.0f};
    int iwork = 0;
    int ifail = 0;
    int info = 0;
        sspevx_(&jobz, &range, &uplo, &n, ap, vl, vu, &il, &iu, abstol, &m, w, z, &ldz, work, &iwork, &ifail, &info);
    ASSERT_TRUE(info == 0, "sspevx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sspevx_basic();
    print_test_summary("sspevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
