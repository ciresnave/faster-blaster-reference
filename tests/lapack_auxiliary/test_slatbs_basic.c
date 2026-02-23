/* Test for slatbs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float *ab, int *ldab, float *x, float *scale, float *cnorm, int *info);

static void test_slatbs_basic(void) {
    TEST_SUITE("slatbs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    char normin = 'N';
    int n = 0;
    int kd = 0;
    float ab[1] = {0.0f};
    int ldab = 0;
    float x[1] = {0.0f};
    float scale[1] = {0.0f};
    float cnorm[1] = {0.0f};
    int info = 0;
        slatbs_(&uplo, &trans, &diag, &normin, &n, &kd, ab, &ldab, x, scale, cnorm, &info);
    ASSERT_TRUE(info == 0, "slatbs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slatbs_basic();
    print_test_summary("slatbs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
