/* Test for ssbgv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w, float *z, int *ldz, float *work, int *info);

static void test_ssbgv_basic(void) {
    TEST_SUITE("ssbgv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobz = 'N';
    char uplo = 'N';
    int n = 0;
    int ka = 1;
    int kb = 1;
    float ab[1] = {0};
    int ldab = 1;
    float bb[1] = {0};
    int ldbb = 1;
    float w[1] = {0};
    float z[1] = {0};
    int ldz = 1;
    float work[1] = {0};
    int info = 0;

    ssbgv_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &info);
    ASSERT_TRUE(info == 0, "ssbgv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssbgv_basic();
    print_test_summary("ssbgv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
