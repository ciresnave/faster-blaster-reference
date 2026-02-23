/* Test for dpbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const double *ab, const int *ldab, double *b, const int *ldb, int *info);

static void test_dpbtrs_basic(void) {
    TEST_SUITE("dpbtrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int kd = 0;
    int nrhs = 0;
    double ab[1] = {0.0};
    int ldab = 0;
    double b[1] = {0.0};
    int ldb = 1;
    int info = 0;
        dpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "dpbtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dpbtrs_basic();
    print_test_summary("dpbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
