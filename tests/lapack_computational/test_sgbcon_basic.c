/* Test for sgbcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgbcon_(const char *norm, const int *n, const int *kl, const int *ku, const float *AB, const int *ldab, const int *ipiv, const float *anorm, float *rcond, float *work, int *iwork, int *info);

static void test_sgbcon_basic(void) {
    TEST_SUITE("sgbcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char norm = 'N';
    int n = 0;
    int kl = 0;
    int ku = 0;
    float AB[1] = {0.0f};
    int ldab = 0;
    int ipiv = 0;
    float anorm[1] = {0.0f};
    float rcond[1] = {0.0f};
    float work[1] = {0.0f};
    int iwork = 0;
    int info = 0;
        sgbcon_(&norm, &n, &kl, &ku, AB, &ldab, &ipiv, anorm, rcond, work, &iwork, &info);
    ASSERT_TRUE(info == 0, "sgbcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgbcon_basic();
    print_test_summary("sgbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
