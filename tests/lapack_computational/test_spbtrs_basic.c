/* Test for spbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const float *ab, const int *ldab, float *b, const int *ldb, int *info);

static void test_spbtrs_basic(void) {
    TEST_SUITE("spbtrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int kd = 0;
    int nrhs = 0;
    float ab[1] = {0.0f};
    int ldab = 0;
    float b[1] = {0.0f};
    int ldb = 1;
    int info = 0;
        spbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "spbtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_spbtrs_basic();
    print_test_summary("spbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
