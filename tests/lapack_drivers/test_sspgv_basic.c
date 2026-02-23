/* Test for sspgv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sspgv_(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz, float *work, int *info);

static void test_sspgv_basic(void) {
    TEST_SUITE("sspgv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int itype = 0;
    char jobz = 'N';
    char uplo = 'N';
    int n = 0;
    float ap[1] = {0.0f};
    float bp[1] = {0.0f};
    float w[1] = {0.0f};
    float z[1] = {0.0f};
    int ldz = 1;
    float work[1] = {0.0f};
    int info = 0;
        sspgv_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &info);
    ASSERT_TRUE(info == 0, "sspgv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sspgv_basic();
    print_test_summary("sspgv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
