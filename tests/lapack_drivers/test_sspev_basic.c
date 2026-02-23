/* Test for sspev_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sspev_(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *info);

static void test_sspev_basic(void) {
    TEST_SUITE("sspev_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobz = 'N';
    char uplo = 'N';
    int n = 0;
    float ap[1] = {0.0f};
    float w[1] = {0.0f};
    float z[1] = {0.0f};
    int ldz = 1;
    float work[1] = {0.0f};
    int info = 0;
        sspev_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &info);
    ASSERT_TRUE(info == 0, "sspev_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sspev_basic();
    print_test_summary("sspev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
