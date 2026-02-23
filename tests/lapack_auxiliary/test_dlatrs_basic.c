/* Test for dlatrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, double *a, int *lda, double *x, double *scale, double *cnorm, int *info);

static void test_dlatrs_basic(void) {
    TEST_SUITE("dlatrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    char normin = 'N';
    int n = 0;
    double a[1] = {0.0};
    int lda = 1;
    double x[1] = {0.0};
    double scale[1] = {0.0};
    double cnorm[1] = {0.0};
    int info = 0;
        dlatrs_(&uplo, &trans, &diag, &normin, &n, a, &lda, x, scale, cnorm, &info);
    ASSERT_TRUE(info == 0, "dlatrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlatrs_basic();
    print_test_summary("dlatrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
