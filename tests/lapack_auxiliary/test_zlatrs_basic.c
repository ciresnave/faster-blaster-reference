/* Test for zlatrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *a, int *lda, double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info);

static void test_zlatrs_basic(void) {
    TEST_SUITE("zlatrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    char normin = 'N';
    int n = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex x[1] = {0.0};
    double _Complex scale[1] = {0.0};
    double _Complex cnorm[1] = {0.0};
    int info = 0;
        zlatrs_(&uplo, &trans, &diag, &normin, &n, a, &lda, x, scale, cnorm, &info);
    ASSERT_TRUE(info == 0, "zlatrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlatrs_basic();
    print_test_summary("zlatrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
