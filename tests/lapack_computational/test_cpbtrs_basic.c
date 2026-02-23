/* Test for cpbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const float _Complex *ab, const int *ldab, float _Complex *b, const int *ldb, int *info);

static void test_cpbtrs_basic(void) {
    TEST_SUITE("cpbtrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int kd = 0;
    int nrhs = 0;
    float _Complex ab[1] = {0.0f};
    int ldab = 0;
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    int info = 0;
        cpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "cpbtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cpbtrs_basic();
    print_test_summary("cpbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
