/* Test for ssbgvd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);

static void test_ssbgvd_basic(void) {
    TEST_SUITE("ssbgvd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobz = 'N';
    char uplo = 'N';
    int n = 0;
    int ka = 0;
    int kb = 0;
    float ab[1] = {0.0f};
    int ldab = 0;
    float bb[1] = {0.0f};
    int ldbb = 0;
    float w[1] = {0.0f};
    float z[1] = {0.0f};
    int ldz = 1;
    float work[1] = {0.0f};
    int lwork = 1;
    int iwork = 0;
    int liwork = 0;
    int info = 0;
        ssbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, &iwork, &liwork, &info);
    ASSERT_TRUE(info == 0, "ssbgvd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssbgvd_basic();
    print_test_summary("ssbgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
