/* Test for ssbev_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssbev_(char *jobz, char *uplo, int *n, int *kd, float *ab, int *ldab, float *w, float *z, int *ldz, float *work, int *info);

static void test_ssbev_basic(void) {
    TEST_SUITE("ssbev_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobz = 'N';
    char uplo = 'L';
    int n = 0;
    int kd = 0;
    float ab[1] = {0};
    int ldab = 1;
    float w[1] = {0};
    float z[1] = {0};
    int ldz = 1;
    float work[1] = {0};
    int info = 0;

    ssbev_(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &info);
    ASSERT_TRUE(info == 0, "ssbev_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssbev_basic();
    print_test_summary("ssbev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
