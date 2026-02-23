/* Test for slatrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, float *a, int *lda, float *x, float *scale, float *cnorm, int *info);

static void test_slatrs_basic(void) {
    TEST_SUITE("slatrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    char normin = 'N';
    int n = 0;
    float a[1] = {0.0f};
    int lda = 1;
    float x[1] = {0.0f};
    float scale[1] = {0.0f};
    float cnorm[1] = {0.0f};
    int info = 0;
        slatrs_(&uplo, &trans, &diag, &normin, &n, a, &lda, x, scale, cnorm, &info);
    ASSERT_TRUE(info == 0, "slatrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slatrs_basic();
    print_test_summary("slatrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
