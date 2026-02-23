/* Test for dgbcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgbcon_(const char *norm, const int *n, const int *kl, const int *ku, const double *AB, const int *ldab, const int *ipiv, const double *anorm, double *rcond, double *work, int *iwork, int *info);

static void test_dgbcon_basic(void) {
    TEST_SUITE("dgbcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char norm = 'N';
    int n = 0;
    int kl = 0;
    int ku = 0;
    double AB[1] = {0.0};
    int ldab = 0;
    int ipiv = 0;
    double anorm[1] = {0.0};
    double rcond[1] = {0.0};
    double work[1] = {0.0};
    int iwork = 0;
    int info = 0;
        dgbcon_(&norm, &n, &kl, &ku, AB, &ldab, &ipiv, anorm, rcond, work, &iwork, &info);
    ASSERT_TRUE(info == 0, "dgbcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgbcon_basic();
    print_test_summary("dgbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
