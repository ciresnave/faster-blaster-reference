/* Test for sspgvd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sspgvd_(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);

static void test_sspgvd_basic(void) {
    TEST_SUITE("sspgvd_ basic");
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
    int lwork = 1;
    int iwork = 0;
    int liwork = 0;
    int info = 0;
        sspgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, &iwork, &liwork, &info);
    ASSERT_TRUE(info == 0, "sspgvd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sspgvd_basic();
    print_test_summary("sspgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
