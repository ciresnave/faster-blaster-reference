/* Test for clatrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *a, int *lda, float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info);

static void test_clatrs_basic(void) {
    TEST_SUITE("clatrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    char normin = 'N';
    int n = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex x[1] = {0.0f};
    float _Complex scale[1] = {0.0f};
    float _Complex cnorm[1] = {0.0f};
    int info = 0;
        clatrs_(&uplo, &trans, &diag, &normin, &n, a, &lda, x, scale, cnorm, &info);
    ASSERT_TRUE(info == 0, "clatrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clatrs_basic();
    print_test_summary("clatrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
