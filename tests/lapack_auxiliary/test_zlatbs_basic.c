/* Test for zlatbs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, double _Complex *ab, int *ldab, double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info);

static void test_zlatbs_basic(void) {
    TEST_SUITE("zlatbs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    char normin = 'N';
    int n = 0;
    int kd = 0;
    double _Complex ab[1] = {0.0};
    int ldab = 0;
    double _Complex x[1] = {0.0};
    double _Complex scale[1] = {0.0};
    double _Complex cnorm[1] = {0.0};
    int info = 0;
        zlatbs_(&uplo, &trans, &diag, &normin, &n, &kd, ab, &ldab, x, scale, cnorm, &info);
    ASSERT_TRUE(info == 0, "zlatbs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlatbs_basic();
    print_test_summary("zlatbs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
